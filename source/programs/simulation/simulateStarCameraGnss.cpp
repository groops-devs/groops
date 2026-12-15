/***********************************************/
/**
* @file simulateStarCameraGnss.cpp
*
* @brief Simulates star camera data for a GNSS satellite based on an attitude model.
*
* @author Sebastian Strasser
* @author Valerin Stokanic
* @date 2020-11-02
*/
/***********************************************/

// Latex documentation
#define DOCSTRING docstring
static const char *docstring = R"(
This program simulates \file{star camera}{instrument} measurements at each satellite position
of \configFile{inputfileOrbit}{instrument}.
The resulting rotation matrices rotate from body frame to inertial frame. The body frame refers
to the IGS-specific (not the manufacturer-specific) body frame, as described by
\href{https://doi.org/10.1016/j.asr.2015.06.019}{Montenbruck et al. (2015)}.
The \configFile{inputfileOrbit}{instrument} must contain velocities
(use \program{OrbitAddVelocityAndAcceleration} if needed).

Information about the attitude mode(s) used by the GNSS satellite may be provided via
\configFile{inputfileAttitudeInfo}{instrument}. This file can be created with
\program{GnssAttitudeInfoCreate}. It contains one or more time-dependent entries,
each defining the default attitude mode, the attitude modes used around orbit noon and
midnight, and some parameters required by the various modes.
If no \configFile{inputfileAttitudeInfo}{instrument} is selected, the program defaults
to a nominal yaw-steering attitude model.
A sufficiently high \config{modelingResolution} ensures that the attitude behavior is modeled properly
at all times.

The attitude behavior is defined by the respective mode. Here is a list of the supported
modes with a brief explanation and references:
\begin{itemize}
\item \textbf{nominalYawSteering}:
      Yaw to keep solar panels aligned to Sun (e.g. most GNSS satellites outside eclipse) [1]
\item \textbf{orbitNormal}:
      Keep fixed yaw angle, for example point X-axis in flight direction (e.g. BDS-2G, BDS-3G, QZS-2G) [1]
\item \textbf{catchUpYawSteering}:
      Yaw at maximum yaw rate to catch up to nominal yaw angle (e.g. GPS-* (noon), GPS-IIR (midnight)) [2, 3]
\item \textbf{shadowMaxYawSteeringAndRecovery}:
      Yaw at maximum yaw rate from shadow start to end, recover after shadow (e.g. GPS-IIA (midnight)) [2]
\item \textbf{shadowMaxYawSteeringAndStop}:
      Yaw at maximum yaw rate from shadow start until nominal yaw angle at shadow end is reached,
      then stop (e.g. GLO-M (midnight)) [4]
\item \textbf{shadowConstantYawSteering}:
      Yaw at constant yaw rate from shadow start to end (e.g. GPS-IIF (midnight)) [3]
\item \textbf{centeredMaxYawSteering}:
      Yaw at maximum yaw rate centered around noon/midnight (e.g. QZS-2I, GLO-M (noon)) [4, 8]
\item \textbf{smoothedYawSteering1}:
      Yaw based on an auxiliary Sun vector for a smooth yaw maneuver (e.g. GAL-1) [5]
\item \textbf{smoothedYawSteering2}:
      Yaw based on a modified yaw-steering law for a smooth yaw maneuver (e.g. GAL-2, BDS-3M, BDS-3I) [5, 6]
\item \textbf{smoothedYawSteering3}:
      Yaw based on a modified Sun elevation angle (e.g. BDS-2I-6/7) [10]
\item \textbf{smoothedYawSteering4}:
      Modified CSNO yaw steering with delayed transition after the beta-angle crosses zero (e.g. BDS-3M-SECM) [9]
\item \textbf{betaDependentOrbitNormal}:
      Switch to orbit normal mode if below beta angle threshold (e.g. BDS-2M, BDS-2I, QZS-1) [7, 8]
\end{itemize}

\fig{!hb}{0.9}{gnssAttitudeModes}{fig:gnssAttitudeModes1}{Overview of attitude modes used by GNSS satellites}

See \program{GnssAttitudeInfoCreate} for more details on which satellite uses which attitude modes
and the required parameters for each mode.

References for the attitude modes:
\begin{enumerate}
\item \href{https://doi.org/10.1016/j.asr.2015.06.019}{Montenbruck et al. (2015)}
\item \href{https://doi.org/10.1007/s10291-008-0092-1}{Kouba (2009)}
\item \href{https://doi.org/10.1007/s10291-016-0562-9}{Kuang et al. (2017)}
\item \href{https://doi.org/10.1016/j.asr.2010.09.007}{Dilssner et al. (2011)}
\item \url{https://www.gsc-europa.eu/support-to-developers/galileo-satellite-metadata#3}
\item \href{https://doi.org/10.1007/s10291-018-0783-1}{Wang et al. (2018)}
\item \href{https://doi.org/10.1017/S0373463318000103}{Li et al. (2018)}
\item \url{https://qzss.go.jp/en/technical/qzssinfo/index.html}
\item \href{https://doi.org/10.1007/s00190-022-01698-7}{Yang et al. (2023)}
\item \url{https://navigation-office.esa.int/attachments/32834483/1/BeiDou_IGSO-6_Yaw_Modeling.pdf}
\end{enumerate}
)";

/***********************************************/

#include "programs/program.h"
#include "base/kepler.h"
#include "base/polynomial.h"
#include "classes/eclipse/eclipse.h"
#include "classes/ephemerides/ephemerides.h"
#include "files/fileInstrument.h"

/***** CLASS ***********************************/

/** @brief Simulates star camera data for a GNSS satellite based on an attitude model.
* @ingroup programsGroup */
class SimulateStarCameraGnss
{
  enum AttitudeMode
  {
    NOMINAL_YAW_STEERING                 = 0,
    ORBIT_NORMAL                         = 1,  // e.g. BDS-2G, BDS-3G, QZS-2G
    CATCH_UP_YAW_STEERING                = 2,  // e.g. GPS-* (noon), GPS-IIR (midnight)
    SHADOW_MAX_YAW_STEERING_AND_RECOVERY = 3,  // e.g. GPS-IIA (midnight)
    SHADOW_MAX_YAW_STEERING_AND_STOP     = 4,  // e.g. GLO-M (midnight)
    SHADOW_CONSTANT_YAW_STEERING         = 5,  // e.g. GPS-IIF (midnight)
    CENTERED_MAX_YAW_STEERING            = 6,  // e.g. QZS-2I, GLO-M (noon)
    SMOOTHED_YAW_STEERING_1              = 7,  // e.g. GAL-1, GPSIII
    SMOOTHED_YAW_STEERING_2              = 8,  // e.g. GAL-2, BDS-3M, BDS-3I
    BETA_DEPENDENT_ORBIT_NORMAL          = 9,  // e.g. BDS-2M, BDS-2I, QZS-1
    SMOOTHED_YAW_STEERING_3              = 10, // e.g. BDS-2I-6/7
    SMOOTHED_YAW_STEERING_4              = 11  // e.g. BDS-3M-SECM (modified CSNO, Yang et al. 2023)
  };

  class AttitudeInfo
  {
  public:
    Time         timeStart;
    AttitudeMode defaultMode;
    AttitudeMode midnightMode;
    AttitudeMode noonMode;
    Double       maxYawRate;
    Double       yawBias;
    Double       midnightBetaThreshold;
    Double       noonBetaThreshold;
    Double       activationThreshold;
    Double       maxManeuverTime;

    AttitudeInfo(const Time &time, const Vector &data)
    {
      timeStart             = time;
      defaultMode           = AttitudeMode(data(0));
      midnightMode          = AttitudeMode(data(1));
      noonMode              = AttitudeMode(data(2));
      maxYawRate            = DEG2RAD*std::fabs(data(3));
      yawBias               = DEG2RAD*data(4);
      midnightBetaThreshold = DEG2RAD*std::fabs(data(5));
      noonBetaThreshold     = DEG2RAD*std::fabs(data(6));
      activationThreshold   = DEG2RAD*std::fabs(data(7));
      maxManeuverTime       = std::fabs(data(8));
    }
  };

  class Epoch
  {
  public:
    Time     time;
    Double   yawAngle, yawRate;
    Double   orbitAngle, betaAngle;
    Vector3d pos, vel;
    Vector3d posSun;
    Bool     isSun;
  };

  std::vector<Epoch>        epochs;
  std::vector<AttitudeInfo> attitudeInfos;

  // helper methods
  Double       wrapAngle(Double angle) const {return angle-2*PI*std::floor((angle+PI)/(2*PI));}  ///< Returns angle wrapped to [-PI, PI).
  AttitudeInfo getAttitudeInfo(const Time &time) const;
  Bool         findShadowBoundaries(UInt idMidnightEpoch, UInt &shadowStart, UInt &shadowEnd) const;
  UInt         catchUpYawAngle(UInt startEpoch, Double maxYawRate, Bool backwards=FALSE);

  // attitude mode methods, returns last computed idEpoch
  void modelNominalYawSteering(Epoch &epoch) const;
  void modelOrbitNormal(Epoch &epoch, const AttitudeInfo &attitudeInfo) const;
  UInt modelCatchUpYawSteering(UInt idEpoch, const AttitudeInfo &attitudeInfo);
  UInt modelShadowMaxYawSteeringAndRecovery(UInt idEpoch, const AttitudeInfo &attitudeInfo);
  UInt modelShadowMaxYawSteeringAndStop(UInt idEpoch, const AttitudeInfo &attitudeInfo);
  UInt modelShadowConstantYawSteering(UInt idEpoch);
  UInt modelCenteredMaxYawSteering(UInt idEpoch, const AttitudeInfo &attitudeInfo);
  UInt modelSmoothedYawSteering1(UInt idEpoch, const AttitudeInfo &attitudeInfo);
  UInt modelSmoothedYawSteering2(UInt idEpoch, const AttitudeInfo &attitudeInfo);
  UInt modelSmoothedYawSteering3(UInt idEpoch, const AttitudeInfo &attitudeInfo);
  UInt modelSmoothedYawSteering4(UInt idEpoch, const AttitudeInfo &attitudeInfo);
  UInt modelBetaDependentOrbitNormal(UInt idEpoch, const AttitudeInfo &attitudeInfo);

public:
  void run(Config &config, Parallel::CommunicatorPtr comm);
};

GROOPS_REGISTER_PROGRAM(SimulateStarCameraGnss, SINGLEPROCESS, "Simulates star camera data for a GNSS satellite based on an attitude model.", Simulation, Gnss, Instrument)

/***********************************************/

void SimulateStarCameraGnss::run(Config &config, Parallel::CommunicatorPtr /*comm*/)
{
  try
  {
    FileName       fileNameStarCamera, fileNameOrbit, fileNameAttitudeInfo;
    Double         modelingResolution;
    UInt           interpolationDegree;
    EphemeridesPtr ephemerides;
    EclipsePtr     eclipse;


    readConfig(config, "outputfileStarCamera",  fileNameStarCamera,   Config::MUSTSET,  "",  "rotation from body frame to CRF");
    readConfig(config, "inputfileOrbit",        fileNameOrbit,        Config::MUSTSET,  "",  "attitude is modeled based on this orbit");
    readConfig(config, "inputfileAttitudeInfo", fileNameAttitudeInfo, Config::OPTIONAL, "{groopsDataDir}/gnss/transmitter/attitudeInfo/attitudeInfo.{svn}.txt", "attitude modes used by the satellite and respective parameters");
    readConfig(config, "interpolationDegree",   interpolationDegree,  Config::DEFAULT,  "7", "polynomial degree for orbit interpolation");
    readConfig(config, "modelingResolution",    modelingResolution,   Config::DEFAULT,  "1", "[s] resolution for attitude model evaluation");
    readConfig(config, "ephemerides",           ephemerides,          Config::MUSTSET,  "",  "");
    readConfig(config, "eclipse",               eclipse,              Config::MUSTSET,  "",  "model to determine if satellite is in Earth's shadow");
    if(isCreateSchema(config)) return;

    // ========================================================

    if(fileNameAttitudeInfo.empty())
    {
      logStatus<<"no attitude info provided, using nominal yaw-steering attitude"<<Log::endl;
      attitudeInfos.push_back(AttitudeInfo(Time(), Vector(9)));
    }
    else
    {
      logStatus<<"read attitude info from file <"<<fileNameAttitudeInfo<<">"<<Log::endl;
      MiscValuesArc arc = InstrumentFile::read(fileNameAttitudeInfo);
      for(auto epoch : arc)
        attitudeInfos.push_back(AttitudeInfo(epoch.time, epoch.data()));
    }

    // ========================================================

    logStatus<<"read orbit file <"<<fileNameOrbit<<">"<<Log::endl;
    const OrbitArc orbitArc = InstrumentFile::read(fileNameOrbit);
    const std::vector<Time> timesOrbit = orbitArc.times();
    if(!orbitArc.size())
      throw(Exception("empty orbit file"));
    if(!orbitArc.front().velocity.r())
      throw(Exception("orbit does not contain velocity data"));

    // increase sampling
    std::vector<Time> times;
    const Time deltaTime = seconds2time(std::fabs(modelingResolution));
    for(UInt i=0; timesOrbit.front()+i*deltaTime<=timesOrbit.back(); i++)
      times.push_back(timesOrbit.front() + i*deltaTime);
    Polynomial polynomial(timesOrbit, interpolationDegree);
    OrbitArc orbit(Arc(times, polynomial.interpolate(times, orbitArc.matrix(), 1), ::Epoch::ORBIT));

    // Kepler-integrate forwards and backwards in time to consider maneuvers at orbit boundaries
    auto keplerExtend = [&](const OrbitEpoch &epochStart, Double integrationStep, Double integrationLimit)
    {
      Kepler kepler(epochStart.time, epochStart.position, epochStart.velocity);
      for(UInt i=1; (i-1)*std::fabs(integrationStep)<=std::fabs(integrationLimit); i++)
      {
        OrbitEpoch epoch;
        epoch.time = epochStart.time + seconds2time(i*integrationStep);
        kepler.orbit(epoch.time, epoch.position, epoch.velocity);
        orbit.push_back(epoch);
      }
    };
    keplerExtend(orbit.back(),   deltaTime.seconds(), getAttitudeInfo(orbit.back().time).maxManeuverTime);
    keplerExtend(orbit.front(), -deltaTime.seconds(), getAttitudeInfo(orbit.front().time).maxManeuverTime);
    std::sort(orbit.begin(), orbit.end(), [](auto &e1, auto &e2){return e1.time<e2.time;});
    times = orbit.times();

    // ========================================================

    // compute beta angle, orbit angle for all epochs
    for(UInt idEpoch=0; idEpoch<orbit.size(); idEpoch++)
    {
      Epoch epoch;
      epoch.time   = orbit.at(idEpoch).time;
      epoch.pos    = orbit.at(idEpoch).position;
      epoch.vel    = orbit.at(idEpoch).velocity;
      epoch.posSun = ephemerides->position(epoch.time, Ephemerides::SUN);
      epoch.isSun  = eclipse->factor(epoch.time, epoch.pos, ephemerides) > 0;

      // Argument of latitude of satellite and sun
      const Vector3d z  = normalize(crossProduct(epoch.pos, epoch.vel));
      const Vector3d x  = normalize(crossProduct(Vector3d(0,0,1), z));
      const Vector3d y  = crossProduct(z, x);
      const Double   u  = std::atan2(inner(epoch.pos, y), inner(epoch.pos, x));
      const Double   u0 = std::atan2(inner(epoch.posSun, y), inner(epoch.posSun, x));
      epoch.orbitAngle  = wrapAngle(u - u0 + PI);
      epoch.betaAngle   = std::acos(inner(-z, epoch.posSun)/epoch.posSun.r()) - PI/2;

      epochs.push_back(epoch);
    }

    // ========================================================

    // compute yaw angle/rate from default attitude mode for all epochs
    for(UInt idEpoch=0; idEpoch<epochs.size(); idEpoch++)
    {
      const AttitudeInfo attitudeInfo = getAttitudeInfo(epochs.at(idEpoch).time);
      switch(attitudeInfo.defaultMode)
      {
        case NOMINAL_YAW_STEERING: modelNominalYawSteering(epochs.at(idEpoch));        break;
        case ORBIT_NORMAL:         modelOrbitNormal(epochs.at(idEpoch), attitudeInfo); break;
        default: throw(Exception(attitudeInfo.defaultMode%"attitude mode is not supported as default attitude mode: %i"s));
      }
    }

    // ========================================================

    // model transitions caused by change of default attitude mode
    AttitudeMode previousDefaultMode = getAttitudeInfo(epochs.front().time).defaultMode;
    for(UInt idEpoch=1; idEpoch<epochs.size(); idEpoch++)
    {
      const AttitudeInfo attitudeInfo = getAttitudeInfo(epochs.at(idEpoch).time);
      if(attitudeInfo.defaultMode == previousDefaultMode)
        continue;
      previousDefaultMode = attitudeInfo.defaultMode;

      if(!attitudeInfo.maxYawRate)
      {
        logWarning<<"default attitude mode change at "<<epochs.at(idEpoch-1).time.dateTimeStr()<<" but unable to model transition because maxYawRate data is missing"<<Log::endl;
        continue;
      }

      epochs.at(idEpoch-1).yawRate = std::copysign(attitudeInfo.maxYawRate, wrapAngle(epochs.at(idEpoch).yawAngle-epochs.at(idEpoch-1).yawAngle));
      catchUpYawAngle(idEpoch-1, attitudeInfo.maxYawRate);
    }

    // ========================================================

    // apply specific attitude modes for noon and midnight
    for(UInt idEpoch=0; idEpoch<epochs.size(); idEpoch++)
    {
      const AttitudeInfo attitudeInfo = getAttitudeInfo(epochs.at(idEpoch).time);
      const AttitudeMode attitudeMode = std::fabs(epochs.at(idEpoch).orbitAngle)<=PI/2 ? attitudeInfo.midnightMode : attitudeInfo.noonMode;

      switch(attitudeMode)
      {
        case NOMINAL_YAW_STEERING:                 modelNominalYawSteering(epochs.at(idEpoch));                           break;
        case ORBIT_NORMAL:                         modelOrbitNormal(epochs.at(idEpoch), attitudeInfo);                    break;
        case CATCH_UP_YAW_STEERING:                idEpoch = modelCatchUpYawSteering(idEpoch, attitudeInfo);              break;
        case SHADOW_MAX_YAW_STEERING_AND_RECOVERY: idEpoch = modelShadowMaxYawSteeringAndRecovery(idEpoch, attitudeInfo); break;
        case SHADOW_MAX_YAW_STEERING_AND_STOP:     idEpoch = modelShadowMaxYawSteeringAndStop(idEpoch, attitudeInfo);     break;
        case SHADOW_CONSTANT_YAW_STEERING:         idEpoch = modelShadowConstantYawSteering(idEpoch);                     break;
        case CENTERED_MAX_YAW_STEERING:            idEpoch = modelCenteredMaxYawSteering(idEpoch, attitudeInfo);          break;
        case SMOOTHED_YAW_STEERING_1:              idEpoch = modelSmoothedYawSteering1(idEpoch, attitudeInfo);            break;
        case SMOOTHED_YAW_STEERING_2:              idEpoch = modelSmoothedYawSteering2(idEpoch, attitudeInfo);            break;
        case SMOOTHED_YAW_STEERING_3:              idEpoch = modelSmoothedYawSteering3(idEpoch, attitudeInfo);            break;
        case SMOOTHED_YAW_STEERING_4:              idEpoch = modelSmoothedYawSteering4(idEpoch, attitudeInfo);            break;
        case BETA_DEPENDENT_ORBIT_NORMAL:          idEpoch = modelBetaDependentOrbitNormal(idEpoch, attitudeInfo);        break;
        default: throw(Exception(attitudeMode%"unknown attitude mode: %i"s));
      }
    }

    // ========================================================

    // Compute output star camera data
    Matrix      data(epochs.size(), 5);
    MatrixSlice quaternions(data.column(1, 4)); // slice of the last 4 columns of data
    for(UInt idEpoch=0; idEpoch<epochs.size(); idEpoch++)
    {
      const Vector3d r   = normalize(epochs.at(idEpoch).pos);
      const Vector3d n   = normalize(crossProduct(epochs.at(idEpoch).pos, epochs.at(idEpoch).vel));
      const Rotary3d rot = Rotary3d(crossProduct(n, r), -n) * rotaryZ(-Angle(epochs.at(idEpoch).yawAngle));
      copy(rot.quaternion().trans(), quaternions.row(idEpoch));
      if((idEpoch > 0) && (inner(quaternions.row(idEpoch), quaternions.row(idEpoch-1)) < 0))
        quaternions.row(idEpoch) *= -1; // ensure same sign for correct interpolation
    }

    logStatus<<"write star camera file <"<<fileNameStarCamera<<">"<<Log::endl;
    polynomial.init(times, interpolationDegree);
    Arc starCameraArc(timesOrbit, polynomial.interpolate(timesOrbit, data, 1), ::Epoch::STARCAMERA);
    InstrumentFile::write(fileNameStarCamera, starCameraArc);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

SimulateStarCameraGnss::AttitudeInfo SimulateStarCameraGnss::getAttitudeInfo(const Time &time) const
{
  try
  {
    auto iter = std::find_if(attitudeInfos.rbegin(), attitudeInfos.rend(), [&](auto info){return info.timeStart<=time;});
    if(iter==attitudeInfos.rend())
      throw(Exception("no attitude modes found for "+time.dateTimeStr()));
    return *iter;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

Bool SimulateStarCameraGnss::findShadowBoundaries(UInt idMidnightEpoch, UInt &shadowStart, UInt &shadowEnd) const
{
  try
  {
    if(epochs.at(idMidnightEpoch).isSun)
      return FALSE; // satellite never entered full shadow

    auto iterEnd   = std::find_if(epochs.begin()+idMidnightEpoch+1, epochs.end(), [&](auto &e){return e.isSun;});
    auto iterStart = std::find_if(std::make_reverse_iterator(epochs.begin()+idMidnightEpoch), epochs.rend(), [&](auto &e){return e.isSun;});
    if((iterStart == epochs.rend()) || (iterEnd == epochs.end()))
      return FALSE;

    shadowStart = std::distance(epochs.begin(), iterStart.base());
    shadowEnd   = std::distance(epochs.begin(), iterEnd-1);
    return TRUE;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

UInt SimulateStarCameraGnss::catchUpYawAngle(UInt startEpoch, Double maxYawRate, Bool backwards)
{
  try
  {
    const Double startYawRate = std::copysign(maxYawRate, epochs.at(startEpoch).yawRate);
    Double previousYawAngleDiff = 0.;
    auto hasCaughtUpYaw = [&](UInt idEpoch)
    {
      Double yawAngle     = wrapAngle(epochs.at(startEpoch).yawAngle + startYawRate*(epochs.at(idEpoch).time-epochs.at(startEpoch).time).seconds());
      Double yawAngleDiff = wrapAngle(epochs.at(idEpoch).yawAngle - yawAngle);

      // Stop once true yaw angle catches up with nominal yaw angle
      if(((previousYawAngleDiff>0. && yawAngleDiff<0.) || (previousYawAngleDiff<0. && yawAngleDiff>0.)) && std::fabs(yawAngleDiff-previousYawAngleDiff)<PI)
        return TRUE;

      previousYawAngleDiff        = yawAngleDiff;
      epochs.at(idEpoch).yawAngle = yawAngle;
      epochs.at(idEpoch).yawRate  = startYawRate;
      return FALSE;
    };

    if(backwards)
    {
      for(UInt idEpoch=startEpoch+1; idEpoch-->0;)
        if(hasCaughtUpYaw(idEpoch))
          return idEpoch;
    }
    else
    {
      for(UInt idEpoch=startEpoch; idEpoch<epochs.size(); idEpoch++)
        if(hasCaughtUpYaw(idEpoch))
          return idEpoch;
    }

    return backwards ? 0 : epochs.size();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

void SimulateStarCameraGnss::modelNominalYawSteering(Epoch &epoch) const
{
  try
  {
    epoch.yawAngle = wrapAngle(std::atan2(-std::tan(epoch.betaAngle), std::sin(epoch.orbitAngle)));
    epoch.yawRate  = epoch.vel.r()/epoch.pos.r() * std::tan(epoch.betaAngle)*std::cos(epoch.orbitAngle) /
                     (std::sin(epoch.orbitAngle)*std::sin(epoch.orbitAngle) + std::tan(epoch.betaAngle)*std::tan(epoch.betaAngle));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

void SimulateStarCameraGnss::modelOrbitNormal(Epoch &epoch, const AttitudeInfo &attitudeInfo) const
{
  try
  {
    Double yawAngle = attitudeInfo.yawBias;
    if(std::fabs(std::fabs(yawAngle)-PI) < 1e-12)
      yawAngle = std::copysign(std::nextafter(PI, 0.), yawAngle);
    epoch.yawAngle = wrapAngle(yawAngle);
    epoch.yawRate  = 0.;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

UInt SimulateStarCameraGnss::modelCatchUpYawSteering(UInt idEpoch, const AttitudeInfo &attitudeInfo)
{
  try
  {
    if(attitudeInfo.maxYawRate==0.)
      throw(Exception("required data missing for model: CATCH_UP_YAW_STEERING (maxYawRate)"));

    // check if maximum yaw rate is exceeded between current and next epoch
    if(!(idEpoch+1<epochs.size() && std::fabs(epochs.at(idEpoch).yawRate)<=attitudeInfo.maxYawRate && std::fabs(epochs.at(idEpoch+1).yawRate)>attitudeInfo.maxYawRate))
      return idEpoch;

    // consider anomalous turns at low beta angle for satellites with yaw bias
    Epoch &startEpoch = epochs.at(idEpoch+1);
    if(attitudeInfo.yawBias!=0. && std::fabs(startEpoch.betaAngle)<std::fabs(attitudeInfo.yawBias) && attitudeInfo.yawBias*startEpoch.betaAngle>0.)
      startEpoch.yawRate = std::copysign(attitudeInfo.maxYawRate, startEpoch.betaAngle-attitudeInfo.yawBias);

    return catchUpYawAngle(idEpoch+1, attitudeInfo.maxYawRate);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

UInt SimulateStarCameraGnss::modelShadowMaxYawSteeringAndRecovery(UInt idEpoch, const AttitudeInfo &attitudeInfo)
{
  try
  {
    if(attitudeInfo.maxYawRate==0.)
      throw(Exception("required data missing for model: SHADOW_MAX_YAW_STEERING_AND_RECOVERY (maxYawRate)"));

    // check if satellite crosses midnight between current and next epoch
    if(!(std::fabs(epochs.at(idEpoch).orbitAngle)<=PI/2 && idEpoch+1<epochs.size() && epochs.at(idEpoch).orbitAngle<0. && epochs.at(idEpoch+1).orbitAngle>=0))
      return idEpoch;

    UInt shadowStart, shadowEnd;
    if(!findShadowBoundaries(idEpoch, shadowStart, shadowEnd))
      return idEpoch; // cannot model maneuver without knowing shadow start and end

    // shadow maneuver
    Double startYawRate = std::copysign(attitudeInfo.maxYawRate, epochs.at(shadowStart).yawRate);
    if(attitudeInfo.yawBias)
      startYawRate = std::copysign(attitudeInfo.maxYawRate, attitudeInfo.yawBias);

    const Double shadowEndNominalYawAngle = epochs.at(shadowEnd).yawAngle;
    for(idEpoch=shadowStart; idEpoch<=shadowEnd; idEpoch++)
    {
      epochs.at(idEpoch).yawAngle = wrapAngle(epochs.at(shadowStart).yawAngle + startYawRate*(epochs.at(idEpoch).time-epochs.at(shadowStart).time).seconds());
      epochs.at(idEpoch).yawRate  = startYawRate;
    }

    // post-shadow recovery maneuver
    epochs.at(shadowEnd).yawRate  = std::copysign(attitudeInfo.maxYawRate, wrapAngle(shadowEndNominalYawAngle-epochs.at(shadowEnd).yawAngle));
    return catchUpYawAngle(shadowEnd, attitudeInfo.maxYawRate);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

UInt SimulateStarCameraGnss::modelShadowMaxYawSteeringAndStop(UInt idEpoch, const AttitudeInfo &attitudeInfo)
{
  try
  {
    if(attitudeInfo.maxYawRate==0.)
      throw(Exception("required data missing for model: SHADOW_MAX_YAW_STEERING_AND_STOP (maxYawRate)"));

    // check if satellite crosses midnight between current and next epoch
    if(!(std::fabs(epochs.at(idEpoch).orbitAngle)<=PI/2 && idEpoch+1<epochs.size() && epochs.at(idEpoch).orbitAngle<0. && epochs.at(idEpoch+1).orbitAngle>=0))
      return idEpoch;

    UInt shadowStart, shadowEnd;
    if(!findShadowBoundaries(idEpoch, shadowStart, shadowEnd))
      return idEpoch; // cannot model maneuver without knowing shadow start and end

    // shadow maneuver (shadow start keeps its nominal yaw angle as starting point of the maximum yaw rate ramp)
    for(idEpoch=shadowStart+1; idEpoch<=shadowEnd; idEpoch++)
    {
      epochs.at(idEpoch).yawAngle = epochs.at(shadowEnd).yawAngle;
      epochs.at(idEpoch).yawRate = 0.;
    }
    catchUpYawAngle(shadowStart, attitudeInfo.maxYawRate);

    return idEpoch;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

UInt SimulateStarCameraGnss::modelShadowConstantYawSteering(UInt idEpoch)
{
  try
  {
    // check if satellite crosses midnight between current and next epoch
    if(!(std::fabs(epochs.at(idEpoch).orbitAngle)<=PI/2 && idEpoch+1<epochs.size() && epochs.at(idEpoch).orbitAngle<0. && epochs.at(idEpoch+1).orbitAngle>=0))
      return idEpoch;

    UInt shadowStart, shadowEnd;
    if(!findShadowBoundaries(idEpoch, shadowStart, shadowEnd))
      return idEpoch; // cannot model maneuver without knowing shadow start and end

    // shadow maneuver
    const Double startYawRate = wrapAngle(epochs.at(shadowEnd).yawAngle-epochs.at(shadowStart).yawAngle)/(epochs.at(shadowEnd).time-epochs.at(shadowStart).time).seconds();
    for(idEpoch=shadowStart; idEpoch<=shadowEnd; idEpoch++)
    {
      epochs.at(idEpoch).yawAngle = wrapAngle(epochs.at(shadowStart).yawAngle + startYawRate*(epochs.at(idEpoch).time-epochs.at(shadowStart).time).seconds());
      epochs.at(idEpoch).yawRate  = startYawRate;
    }

    return idEpoch;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

UInt SimulateStarCameraGnss::modelCenteredMaxYawSteering(UInt idEpoch, const AttitudeInfo &attitudeInfo)
{
  try
  {
    if(attitudeInfo.maxYawRate==0.)
      throw(Exception("required data missing for model: CENTERED_MAX_YAW_STEERING (maxYawRate)"));

    if(std::fabs(epochs.at(idEpoch).orbitAngle)<=PI/2) // satellite is in midnight half of the orbit
    {
      Bool hasCrossedMidnight = idEpoch+1<epochs.size() && wrapAngle(epochs.at(idEpoch).orbitAngle)<0. &&  wrapAngle(epochs.at(idEpoch+1).orbitAngle)>=0;
      Bool isModeActive = attitudeInfo.midnightBetaThreshold==0. || std::abs(epochs.at(idEpoch).betaAngle)<attitudeInfo.midnightBetaThreshold;
      if(!hasCrossedMidnight || !isModeActive)
        return idEpoch;
    }
    else // satellite is in noon half of the orbit
    {
      Bool hasCrossedNoon = idEpoch+1<epochs.size() && wrapAngle(epochs.at(idEpoch).orbitAngle+PI)<0. &&  wrapAngle(epochs.at(idEpoch+1).orbitAngle+PI)>=0;
      Bool isModeActive = attitudeInfo.noonBetaThreshold==0. || std::abs(epochs.at(idEpoch).betaAngle)<attitudeInfo.noonBetaThreshold;
      if(!hasCrossedNoon || !isModeActive)
        return idEpoch;
    }

    catchUpYawAngle(idEpoch+1, attitudeInfo.maxYawRate, TRUE/*backwards*/);
    return catchUpYawAngle(idEpoch+1, attitudeInfo.maxYawRate);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

UInt SimulateStarCameraGnss::modelSmoothedYawSteering1(UInt idEpoch, const AttitudeInfo &attitudeInfo)
{
  try
  {
    const Double sinBetaX = std::sin(15.0*DEG2RAD);
    const Double betaThreshold = (std::fabs(epochs.at(idEpoch).orbitAngle)<=PI/2) ? attitudeInfo.midnightBetaThreshold : attitudeInfo.noonBetaThreshold;
    const Double sinBetaY = std::sin(betaThreshold!=0. ? betaThreshold : 2.0*DEG2RAD); // default: Galileo value

    auto computeS0 = [&](const Epoch &epoch)
    {
      Vector3d r = normalize(epoch.pos);
      Vector3d n = normalize(crossProduct(epoch.pos, epoch.vel));
      return Rotary3d(crossProduct(n, r), -n).inverseRotate(normalize(epoch.posSun-epoch.pos));
    };

    auto isInAuxiliaryRegion = [&](const Vector3d &S0) {return std::fabs(S0.x())<sinBetaX && std::fabs(S0.y())<sinBetaY;};

    if(idEpoch+1<epochs.size() && isInAuxiliaryRegion(computeS0(epochs.at(idEpoch+1))) && !isInAuxiliaryRegion(computeS0(epochs.at(idEpoch))))
    {
      const Double Gamma = (computeS0(epochs.at(idEpoch+1)).y()<0 ? -1 : 1);
      for(UInt i=idEpoch+2; i<epochs.size(); i++)
      {
        const Vector3d S0 = computeS0(epochs.at(i));
        if(!isInAuxiliaryRegion(S0))
          return i;

        const Double g   = std::cos(PI*std::fabs(S0.x())/sinBetaX);
        const Double SHy = 0.5*(sinBetaY*Gamma + S0.y()) + 0.5*(sinBetaY*Gamma - S0.y()) * g;
        epochs.at(i).yawAngle = std::atan2(SHy, S0.x());
      }
    }

    return idEpoch;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

UInt SimulateStarCameraGnss::modelSmoothedYawSteering2(UInt idEpoch, const AttitudeInfo &attitudeInfo)
{
  try
  {
    if(attitudeInfo.activationThreshold==0. || attitudeInfo.maxManeuverTime==0. ||
       (std::fabs(epochs.at(idEpoch).orbitAngle)<=PI/2 ? attitudeInfo.midnightBetaThreshold : attitudeInfo.noonBetaThreshold)==0.)
      throw(Exception("required data missing for model: SMOOTHED_YAW_STEERING_2 (betaThreshold, activationThreshold, maxManeuverTime)"));

    auto isUsingModifiedLaw = [&](const Epoch &epoch)
    {
      Vector3d n = crossProduct(epoch.pos, epoch.vel);
      Double epsilon = std::acos(inner(normalize(epoch.pos), normalize(crossProduct(n, crossProduct(n, epoch.posSun)))));
      if(epsilon>PI/2)
        epsilon = PI - epsilon;

      if(std::fabs(epoch.orbitAngle)<=PI/2) // satellite is in midnight half of the orbit
        return std::fabs(epoch.betaAngle)<attitudeInfo.midnightBetaThreshold && std::fabs(epsilon)<attitudeInfo.activationThreshold;
      else // satellite is in noon half of the orbit
        return std::fabs(epoch.betaAngle)<attitudeInfo.noonBetaThreshold && std::fabs(epsilon)<attitudeInfo.activationThreshold;
    };

    // for satellite orbits with high eccentricity, calculate the variable maneuver time (i.e. for GAL-FOC SVNs E201 and E202)
    if(idEpoch+1<epochs.size() && isUsingModifiedLaw(epochs.at(idEpoch+1)) && !isUsingModifiedLaw(epochs.at(idEpoch)))
    {
      const Epoch &entry = epochs.at(idEpoch+1);
      const Double eccentricity = (((entry.vel.quadsum() - DEFAULT_GM/entry.pos.r()) * entry.pos - inner(entry.pos, entry.vel) * entry.vel) / DEFAULT_GM).norm();
      Double maneuverTime = attitudeInfo.maxManeuverTime;

      if(eccentricity >= 0.1)
      {
        UInt eccEnd = idEpoch + 1;
        while(eccEnd < epochs.size() && isUsingModifiedLaw(epochs.at(eccEnd)))
          eccEnd++;

        if(eccEnd < epochs.size())
          maneuverTime = 2 * (epochs.at(eccEnd-1).time - entry.time).seconds();
        else
          maneuverTime = 4 * attitudeInfo.activationThreshold / (crossProduct(entry.pos, entry.vel).r() / entry.pos.quadsum());
      }

      const Double offset = std::copysign(PI/2, entry.yawAngle);
      for(UInt i=idEpoch+2; i<epochs.size(); i++)
      {
        if(!isUsingModifiedLaw(epochs.at(i)))
          return i-1;

        const Double tMod = (epochs.at(i).time - entry.time).seconds();
        epochs.at(i).yawAngle = offset + (entry.yawAngle - offset) * std::cos(2*PI/maneuverTime * tMod);
      }

      return epochs.size()-1;
    }

    return idEpoch;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

// BDS IGSO-6/7, BDS-3S satellite yaw-steering model (Dilssner, 2017): smoothly replace beta by +/-betaLimit around noon and midnight.
UInt SimulateStarCameraGnss::modelSmoothedYawSteering3(UInt idEpoch, const AttitudeInfo &attitudeInfo)
{
  try
  {
    constexpr Double smoothingFactor = 80000.; // Dilssner (2017)
    Epoch &epoch = epochs.at(idEpoch);
    const Double betaLimit = std::fabs(epoch.orbitAngle)<=PI/2 ? attitudeInfo.midnightBetaThreshold : attitudeInfo.noonBetaThreshold;
    if(betaLimit==0.)
      throw(Exception("required data missing for model: SMOOTHED_YAW_STEERING_3 (betaThreshold)"));
    if(std::fabs(epoch.betaAngle)>betaLimit)
      return idEpoch;

    const Double sinOrbitAngle = std::sin(epoch.orbitAngle);
    const Double smoothing = 1./(1. + smoothingFactor*std::pow(sinOrbitAngle, 4));
    const Double smoothingDerivative = -4.*smoothingFactor*smoothing*smoothing*std::cos(epoch.orbitAngle)*std::pow(sinOrbitAngle, 3);
    const Double betaDifference = std::copysign(betaLimit, epoch.betaAngle)-epoch.betaAngle;
    const Double betaModified = epoch.betaAngle + smoothing*betaDifference;
    const Double betaModifiedDerivative = smoothingDerivative*betaDifference;
    const Double tangentBeta = std::tan(betaModified);
    const Double denominator = tangentBeta*tangentBeta + sinOrbitAngle*sinOrbitAngle;

    epoch.yawAngle = wrapAngle(std::atan2(-tangentBeta, sinOrbitAngle));
    epoch.yawRate  = epoch.vel.r()/epoch.pos.r() * (std::cos(epoch.orbitAngle)*tangentBeta -
                     betaModifiedDerivative*sinOrbitAngle/(std::cos(betaModified)*std::cos(betaModified))) / denominator;
    return idEpoch;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

// Modified CSNO model for BDS-3 SECM MEO satellites (Yang et al. 2023)
UInt SimulateStarCameraGnss::modelSmoothedYawSteering4(UInt idEpoch, const AttitudeInfo &attitudeInfo)
{
  try
  {
    // beta threshold for the current half of the orbit (midnight or noon)
    auto betaThreshold = [&](const Epoch &epoch) { return std::fabs(epoch.orbitAngle)<=PI/2 ? attitudeInfo.midnightBetaThreshold : attitudeInfo.noonBetaThreshold; };

    if(attitudeInfo.maxYawRate==0. || attitudeInfo.activationThreshold==0. || betaThreshold(epochs.at(idEpoch))==0.)
      throw(Exception("required data missing for model: SMOOTHED_YAW_STEERING_4 (maxYawRate, betaThreshold, activationThreshold)"));

    // yaw angle and rate of the nominal yaw-steering law evaluated for beta fixed to betaSign*betaThreshold
    auto modelCsnoYaw = [&](Epoch &epoch, Double betaSign)
    {
      const Double beta      = betaSign*betaThreshold(epoch);
      const Double tanBeta   = std::tan(beta);
      const Double sinOrbit  = std::sin(epoch.orbitAngle);
      const Double cosOrbit  = std::cos(epoch.orbitAngle);
      epoch.yawAngle = wrapAngle(std::atan2(-tanBeta, sinOrbit));
      epoch.yawRate  = epoch.vel.r()/epoch.pos.r() * tanBeta*cosOrbit / (sinOrbit*sinOrbit + tanBeta*tanBeta);
    };

    // above the threshold the nominal yaw steering from the default mode is used
    Epoch &epoch = epochs.at(idEpoch);
    if(std::fabs(epoch.betaAngle)>betaThreshold(epoch))
      return idEpoch;

    // below the threshold the CSNO branch with beta fixed to the threshold with the sign of the current beta is used
    modelCsnoYaw(epoch, epoch.betaAngle>=0. ? 1. : -1.);
    // a transition is only started at the epoch just before beta crosses zero
    if(idEpoch+1>=epochs.size() || epoch.betaAngle*epochs.at(idEpoch+1).betaAngle>0.)
      return idEpoch;

    // after the crossing: keep the old branch until the activation yaw angle is reached, then ramp to the new branch
    const Double betaDirection = epochs.at(idEpoch+1).betaAngle>epoch.betaAngle ? 1. : -1.;
    Epoch  startEpoch;
    Double yawRate = 0., previousYawDifference = 0.;
    Bool   newBranch = FALSE;
    for(UInt i=idEpoch+1; i<epochs.size() && std::fabs(epochs.at(i).betaAngle)<betaThreshold(epochs.at(i)); i++)
    {
      Epoch targetEpoch = epochs.at(i); // new branch
      modelCsnoYaw(targetEpoch, betaDirection);
      if(!newBranch)
      {
        // delayed transition, old branch continues until abs(yaw) <= activationThreshold
        modelCsnoYaw(epochs.at(i), -betaDirection);
        if(std::fabs(epochs.at(i).yawAngle)>attitudeInfo.activationThreshold)
          continue;
        // start of the ramp, yaw rate points towards the new branch
        startEpoch = epochs.at(i);
        yawRate    = std::copysign(attitudeInfo.maxYawRate, wrapAngle(targetEpoch.yawAngle-startEpoch.yawAngle));
        previousYawDifference = wrapAngle(startEpoch.yawAngle-targetEpoch.yawAngle);
        newBranch  = TRUE;
      }

      // linear yaw ramp with constant rate; ends when it intersects the new branch
      const Double yawAngle      = wrapAngle(startEpoch.yawAngle + yawRate*(epochs.at(i).time-startEpoch.time).seconds());
      const Double yawDifference = wrapAngle(yawAngle-targetEpoch.yawAngle);
      if((previousYawDifference>0. && yawDifference<=0.) || (previousYawDifference<0. && yawDifference>=0.))
      {
        epochs.at(i) = targetEpoch; // ramp reached the new branch
        return i;
      }

      previousYawDifference = yawDifference;
      epochs.at(i).yawAngle = yawAngle;
      epochs.at(i).yawRate  = yawRate;
    }

    return idEpoch; // transition not completed within the beta region: epochs keep the above assigned values
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

UInt SimulateStarCameraGnss::modelBetaDependentOrbitNormal(UInt idEpoch, const AttitudeInfo &attitudeInfo)
{
  try
  {
    if(attitudeInfo.maxYawRate==0. || attitudeInfo.activationThreshold==0. || attitudeInfo.maxManeuverTime==0. ||
       (std::fabs(epochs.at(idEpoch).orbitAngle)<=PI/2 ? attitudeInfo.midnightBetaThreshold : attitudeInfo.noonBetaThreshold)==0.)
      throw(Exception("required data missing for model: BETA_DEPENDENT_ORBIT_NORMAL (maxYawRate, betaThreshold, activationThreshold, maxManeuverTime)"));

    auto isBelowBetaThreshold = [&](auto &epoch)
    {
      return std::fabs(epoch.betaAngle)<(std::fabs(epoch.orbitAngle)<=PI/2 ? attitudeInfo.midnightBetaThreshold : attitudeInfo.noonBetaThreshold);
    };
    auto isBelowYawThreshold = [&](auto &epoch) {return std::fabs(wrapAngle(epoch.yawAngle+attitudeInfo.yawBias))<=attitudeInfo.activationThreshold;};

    if(!(idEpoch+1<epochs.size() && isBelowBetaThreshold(epochs.at(idEpoch)) && !isBelowYawThreshold(epochs.at(idEpoch)) && isBelowYawThreshold(epochs.at(idEpoch+1))))
      return idEpoch;

    UInt idEpochEnd = idEpoch+1;
    for(UInt i=idEpoch+1; (i<epochs.size()) && isBelowBetaThreshold(epochs.at(i)); i++)
      if(isBelowYawThreshold(epochs.at(i)))
        idEpochEnd = i;

    if((epochs.at(idEpochEnd).time-epochs.at(idEpoch+1).time).seconds()*attitudeInfo.maxYawRate<attitudeInfo.activationThreshold)
      return idEpoch; // period in orbit normal mode would be shorter than period required for transition

    const Double yawRateEntry = (wrapAngle(epochs.at(idEpoch).yawAngle   -attitudeInfo.yawBias)>=0.) ? -attitudeInfo.maxYawRate :  attitudeInfo.maxYawRate;
    const Double yawRateExit  = (wrapAngle(epochs.at(idEpochEnd).yawAngle-attitudeInfo.yawBias)>=0.) ?  attitudeInfo.maxYawRate : -attitudeInfo.maxYawRate;
    for(UInt i=idEpoch+1; i<=idEpochEnd; i++)
      modelOrbitNormal(epochs.at(i), attitudeInfo);
    epochs.at(idEpoch).yawRate = yawRateEntry;
    catchUpYawAngle(idEpoch, attitudeInfo.maxYawRate);
    epochs.at(idEpochEnd).yawRate = yawRateExit;
    return catchUpYawAngle(idEpochEnd, attitudeInfo.maxYawRate);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/
