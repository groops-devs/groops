/***********************************************/
/**
* @file gnssReceiverGeneratorStationNetwork.cpp
*
* @brief GNSS ground station network.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2021-02-25
*
*/
/***********************************************/

#include "base/import.h"
#include "base/string.h"
#include "base/planets.h"
#include "config/config.h"
#include "inputOutput/logging.h"
#include "inputOutput/system.h"
#include "files/fileGnssSignalBias.h"
#include "files/filePlatform.h"
#include "files/fileInstrument.h"
#include "files/fileMatrix.h"
#include "files/fileStringTable.h"
#include "classes/gravityfield/gravityfield.h"
#include "classes/tides/tides.h"
#include "gnss/gnss.h"
#include "gnss/gnssReceiver.h"
#include "gnss/gnssTransmitter.h"
#include "gnss/gnssReceiverGenerator/gnssReceiverGenerator.h"
#include "gnss/gnssReceiverGenerator/gnssReceiverGeneratorStationNetwork.h"

/***********************************************/

GnssReceiverGeneratorStationNetwork::GnssReceiverGeneratorStationNetwork(Config &config)
{
  try
  {
    std::string choice;
    maxStationCount = MAX_UINT;

    readConfig(config, "inputfileStationList",               fileNameStationList,     Config::MUSTSET,  "", "string table of station names, defines loop variable {station}");
    readConfig(config, "maxStationCount",                    maxStationCount,         Config::OPTIONAL, "", "maximum number of stations to be used");
    readConfig(config, "inputfileStationInfo",               fileNameStationInfo,     Config::MUSTSET,  "{groopsDataDir}/gnss/receiverStation/stationInfo/igs/stationInfo.{station}.xml", "platform file, loop variable: {station}", {"station"});
    readConfig(config, "inputfileAntennaDefinition",         fileNameAntennaDef,      Config::MUSTSET,  "{groopsDataDir}/gnss/receiverStation/antennaDefinition/igs/igs20/antennaDefinition_igs20.dat", "antenna center offsets and variations (ANTEX like)");
    if(readConfigChoice(config, "noAntennaPatternFound", choice, Config::MUSTSET, "ignoreObservation", "what should happen if no antenna pattern is found for an observation"))
    {
      if(readConfigChoiceElement(config, "ignoreObservation",   choice, "ignore observation if no matching pattern is found"))
        noPatternFoundAction = GnssAntennaDefinition::NoPatternFoundAction::IGNORE_OBSERVATION;
      if(readConfigChoiceElement(config, "useNearestFrequency", choice, "use pattern of nearest frequency if no matching pattern is found"))
        noPatternFoundAction = GnssAntennaDefinition::NoPatternFoundAction::USE_NEAREST_FREQUENCY;
      if(readConfigChoiceElement(config, "throwException",      choice, "throw exception if no matching pattern is found"))
        noPatternFoundAction = GnssAntennaDefinition::NoPatternFoundAction::THROW_EXCEPTION;
      endChoice(config);
    }
    readConfig(config, "inputfileReceiverDefinition",        fileNameReceiverDef,     Config::OPTIONAL, "", "observed signal types");
    readConfig(config, "inputfileAccuracyDefinition",        fileNameAccuracyDef,     Config::MUSTSET,  "{groopsDataDir}/gnss/receiverStation/accuracyDefinition/accuracyDefinition.xml", "elevation and azimuth dependent accuracy");
    readConfig(config, "inputfileStationPosition",           fileNameStationPosition, Config::OPTIONAL, "{groopsDataDir}/gnss/receiverStation/position/igs/igs20/stationPosition.{station}.dat", "loop variable: {station}.", {"station"});
    readConfig(config, "disableStationWithoutPosition",      disableWithoutPosition,  Config::DEFAULT,  "0",    "drop stations without apriori position");
    readConfig(config, "inputfileClock",                     fileNameClock,           Config::OPTIONAL, "",     "loop variable: {station}", {"station"});
    readConfig(config, "inputfileObservations",              fileNameObs,             Config::OPTIONAL, "gnssReceiver_{loopTime:%D}.{station}.dat", "loop variable: {station}", {"station"});
    readConfig(config, "loadingDisplacement",                gravityfield,            Config::DEFAULT,  "",     "loading deformation");
    readConfig(config, "tidalDisplacement",                  tides,                   Config::DEFAULT,  "",     "tidal deformation");
    readConfig(config, "ephemerides",                        ephemerides,             Config::OPTIONAL, "jpl",  "for tidal deformation");
    readConfig(config, "inputfileDeformationLoadLoveNumber", deformationName,         Config::MUSTSET,  "{groopsDataDir}/loading/deformationLoveNumbers_CM_Gegout97.txt", "");
    readConfig(config, "inputfilePotentialLoadLoveNumber",   potentialName,           Config::OPTIONAL, "{groopsDataDir}/loading/loadLoveNumbers_Gegout97.txt", "if full potential is given and not only loading potential");
    readConfig(config, "useType",                            useType,                 Config::OPTIONAL, "",     "only use observations that match any of these patterns");
    readConfig(config, "ignoreType",                         ignoreType,              Config::OPTIONAL, "",     "ignore observations that match any of these patterns");
    readConfig(config, "elevationCutOff",                    elevationCutOff,         Config::DEFAULT,  "5",    "[deg] ignore observations below cutoff");
    readConfig(config, "elevationTrackMinimum",              elevationTrackMinimum,   Config::DEFAULT,  "15",   "[deg] ignore tracks that never exceed minimum elevation");
    readConfig(config, "minObsCountPerTrack",                minObsCountPerTrack,     Config::DEFAULT,  "60",   "tracks with less number of epochs with observations are dropped");
    readConfig(config, "minEstimableEpochsRatio",            minEstimableEpochsRatio, Config::DEFAULT,  "0.75", "[0,1] drop stations with lower ratio of estimable epochs to total epochs");
    if(readConfigSequence(config, "preprocessing", Config::MUSTSET, "", "settings for preprocessing of observations/stations"))
    {
      readConfig(config, "printStatistics",       printInfo,           Config::DEFAULT,  "0",    "print preprocesssing statistics for all receivers");
      readConfig(config, "huber",                 huber,               Config::DEFAULT,  "2.5",  "residuals > huber*sigma0 are downweighted");
      readConfig(config, "huberPower",            huberPower,          Config::DEFAULT,  "1.5",  "residuals > huber: sigma=(e/huber)^huberPower*sigma0");
      readConfig(config, "codeMaxPositionDiff",   codeMaxPosDiff,      Config::DEFAULT,  "100",  "[m] max. allowed position error by PPP code only clock error estimation");
      readConfig(config, "denoisingLambda",       denoisingLambda,     Config::DEFAULT,  "5",    "regularization parameter for total variation denoising used in cylce slip detection");
      readConfig(config, "tecWindowSize",         tecWindowSize,       Config::DEFAULT,  "15",   "(0 = disabled) window size for TEC smoothness evaluation used in cycle slip detection");
      readConfig(config, "tecSigmaFactor",        tecSigmaFactor,      Config::DEFAULT,  "3.5",  "factor applied to moving standard deviation used as threshold in TEC smoothness evaluation during cycle slip detection");
      readConfig(config, "outputfileTrackBefore", fileNameTrackBefore, Config::OPTIONAL, "",     "variables: {station}, {prn}, {trackTimeStart}, {trackTimeEnd}, {types}, TEC and MW-like combinations in cycles for each track before cycle slip detection", {"station", "prn", "trackTimeStart", "trackTimeEnd", "types"});
      readConfig(config, "outputfileTrackAfter",  fileNameTrackAfter,  Config::OPTIONAL, "",     "variables: {station}, {prn}, {trackTimeStart}, {trackTimeEnd}, {types}, TEC and MW-like combinations in cycles for each track after cycle slip detection",  {"station", "prn", "trackTimeStart", "trackTimeEnd", "types"});
      endSequence(config);
    } // readConfigSequence(preprocessing)
    if(isCreateSchema(config)) return;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

void GnssReceiverGeneratorStationNetwork::init(std::vector<GnssType> simulationTypes, const std::vector<Time> &times, const Time &timeMargin,
                                               const std::vector<GnssTransmitterPtr> &transmitters, EarthRotationPtr earthRotation,
                                               Parallel::CommunicatorPtr comm, std::vector<GnssReceiverPtr> &receiversAll)
{
  try
  {
    logStatus<<"init station network"<<Log::endl;
    Bool isSimulation = simulationTypes.size();
    if(isSimulation && !fileNameObs.empty())
      logWarningOnce<<"ignoring inputfileObservations"<<Log::endl;

    std::vector<GnssAntennaDefinitionPtr> antennaDefList;
    if(!fileNameAntennaDef.empty())
      readFileGnssAntennaDefinition(fileNameAntennaDef, antennaDefList);

    std::vector<GnssReceiverDefinitionPtr> receiverDefList;
    if(!fileNameReceiverDef.empty())
      readFileGnssReceiverDefinition(fileNameReceiverDef, receiverDefList);

    std::vector<GnssAntennaDefinitionPtr> accuracyDefList;
    if(!fileNameAccuracyDef.empty())
      readFileGnssAntennaDefinition(fileNameAccuracyDef, accuracyDefList);

    std::vector<std::vector<std::string>> stationName;
    readFileStringTable(fileNameStationList, stationName);
    VariableList fileNameVariableList;
    std::vector<std::vector<GnssReceiverPtr>> receiversWithAlternatives(stationName.size());
    for(UInt i=0; i<stationName.size(); i++)
      for(UInt k=0; k<stationName.at(i).size(); k++) // alternatives
      {
        try
        {
          fileNameVariableList.setVariable("station", stationName.at(i).at(k));
          if(!isSimulation && !System::exists(fileNameObs(fileNameVariableList)))
            continue;

          Platform platform;
          readFilePlatform(fileNameStationInfo(fileNameVariableList), platform);
          platform.name = stationName.at(i).at(k);
          platform.fillGnssAntennaDefinition(antennaDefList);
          platform.fillGnssReceiverDefinition(receiverDefList);
          platform.fillGnssAccuracyDefinition(accuracyDefList);

          // approximate station position
          if(!fileNameStationPosition.empty())
          {
            try
            {
              if(!System::exists(fileNameStationPosition(fileNameVariableList)))
                throw(Exception("file <"+fileNameStationPosition(fileNameVariableList).str()+"> not exist"));
              const Time timesMid = 0.5*(times.front()+times.back());
              Vector3dArc arc = InstrumentFile::read(fileNameStationPosition(fileNameVariableList));
              auto iter = std::min_element(arc.begin(), arc.end(), [&](const Epoch &e1, const Epoch &e2)
                                          {return std::fabs((e1.time-timesMid).mjd()) < std::fabs((e2.time-timesMid).mjd());});
              if(!arc.size() || ((arc.size() > 1) && (std::fabs((iter->time-timesMid).mjd()) > 0.5*medianSampling(arc.times()).mjd())))
                throw(Exception("No a-priori position found"));
              platform.approxPosition = iter->vector3d;
            }
            catch(std::exception &e)
            {
              if(disableWithoutPosition)
                throw;
            }
          }

          // test completeness of antennas
          for(const auto &instrument : platform.equipments)
          {
            auto antenna = std::dynamic_pointer_cast<PlatformGnssAntenna>(instrument);
            if(antenna && antenna->timeEnd > times.front() && antenna->timeStart <= times.back() && (!antenna->antennaDef || !antenna->accuracyDef))
              logWarningOnce<<platform.markerName<<"."<<platform.markerNumber<<": No "<<(!antenna->antennaDef ? "antenna" : "accuracy")<<" definition found for "<<antenna->str()<<Log::endl;
          }

          GnssReceiverPtr recv = std::make_shared<GnssReceiver>(FALSE, TRUE, platform, noPatternFoundAction, Vector(times.size(), TRUE), TRUE, 1.);
          receiversWithAlternatives.at(i).push_back(recv);
        }
        catch(std::exception &e)
        {
          logWarningOnce<<stationName.at(i).at(k)<<" disabled: "<<e.what()<<Log::endl;
        }
      }

    // remove empty stations
    receiversWithAlternatives.erase(std::remove_if(receiversWithAlternatives.begin(), receiversWithAlternatives.end(),
                                                   [](auto x) {return !x.size();}), receiversWithAlternatives.end());

    // read observations at single nodes
    // ---------------------------------
    if(isSimulation)
      logStatus<<"simulate zero observations"<<Log::endl;
    else
      logStatus<<"read observations"<<Log::endl;
    Vector receiverAlternative(receiversWithAlternatives.size());
    Log::Timer timer(receiversWithAlternatives.size());
    for(UInt i=0; i<receiversWithAlternatives.size(); i++)
      if(i%Parallel::size(comm) == Parallel::myRank(comm)) // distribute to nodes
      {
        timer.loopStep(i);
        for(UInt k=0; k<receiversWithAlternatives.at(i).size(); k++) // test alternatives
        {
          try
          {
            fileNameVariableList.setVariable("station", receiversWithAlternatives.at(i).at(k)->name());
            GnssReceiverPtr recv = receiversWithAlternatives.at(i).at(k);
            recv->isMyRank_ = TRUE;

            recv->times = times;
            recv->clk.resize(times.size(), 0);
            recv->pos.resize(times.size(), recv->platform.approxPosition);
            recv->vel.resize(times.size());
            recv->offset.resize(times.size());
            recv->global2local.resize(times.size(), inverse(localNorthEastUp(recv->platform.approxPosition, Ellipsoid())));
            recv->global2antenna.resize(times.size());
            for(UInt idEpoch=0; idEpoch<times.size(); idEpoch++)
            {
              auto antenna = recv->platform.findEquipment<PlatformGnssAntenna>(times.at(idEpoch));
              if(antenna && antenna->antennaDef && antenna->accuracyDef)
              {
                recv->offset.at(idEpoch)         = antenna->position - recv->platform.referencePoint(times.at(idEpoch));
                recv->global2antenna.at(idEpoch) = antenna->local2antennaFrame * recv->global2local.at(idEpoch);
              }
              else
                recv->disable(idEpoch, "missing antenna/accuracy patterns");
            }

            recv->preprocessingInfo("init()");

            auto rotationCrf2Trf = std::bind(&EarthRotation::rotaryMatrix, earthRotation, std::placeholders::_1);
            if(isSimulation)
            {
              recv->simulateZeroObservations(simulationTypes, transmitters, rotationCrf2Trf, elevationCutOff,
                                             useType, ignoreType, GnssObservation::RANGE | GnssObservation::PHASE);
            }
            else
            {
              recv->readObservations(fileNameObs(fileNameVariableList), transmitters, rotationCrf2Trf, timeMargin, elevationCutOff,
                                     useType, ignoreType, GnssObservation::RANGE | GnssObservation::PHASE);
            }

            auto enoughEpochs = [&]()
            {
              // count epochs with observations
              UInt countEpochs = 0;
              for(UInt idEpoch=0; idEpoch<times.size(); idEpoch++)
                if(recv->useable(idEpoch))
                  countEpochs++;
              return (countEpochs*recv->observationSampling >= minEstimableEpochsRatio*times.size()*medianSampling(times).seconds());
            };

            if(!enoughEpochs())
              continue;

            // clock file
            // ----------
            if(!fileNameClock.empty())
            {
              try
              {
                MiscValueArc arc = InstrumentFile::read(fileNameClock(fileNameVariableList));
                UInt idEpoch = 0;
                for(UInt arcEpoch=0; arcEpoch<arc.size(); arcEpoch++)
                {
                  while((idEpoch < recv->times.size()) && (recv->times.at(idEpoch)+timeMargin < arc.at(arcEpoch).time))
                    recv->disable(idEpoch++, "missing clock data in file");
                  if(idEpoch >= recv->times.size())
                    break;
                  if((arc.at(arcEpoch).time+timeMargin < recv->times.at(idEpoch)) || !recv->useable(idEpoch))
                    continue;
                  recv->clk.at(idEpoch++) = arc.at(arcEpoch).value;
                }
                for(; idEpoch<times.size(); idEpoch++)
                  recv->disable(idEpoch, "missing clock data in file");

                recv->preprocessingInfo("readClockFile()");
                if(!enoughEpochs())
                {
                  logWarning<<"Not enough valid epochs in clock file <"<<fileNameClock(fileNameVariableList)<<">, disabling receiver."<<Log::endl;
                  continue;
                }
              }
              catch(std::exception &/*e*/)
              {
                logWarning<<"Unable to read clock file <"<<fileNameClock(fileNameVariableList)<<">, disabling receiver."<<Log::endl;
                continue;
              }
            }

            // found valid station
            receiverAlternative(i) = k+1;
            break;
          }
          catch(std::exception &e)
          {
            logWarning<<receiversWithAlternatives.at(i).at(k)->name()<<" disabled: "<<e.what()<<Log::endl;
          }
        }
      }
    Parallel::barrier(comm);
    timer.loopEnd();
    Parallel::reduceSum(receiverAlternative, 0, comm);
    Parallel::broadCast(receiverAlternative, 0, comm);

    // store valid receivers
    // ---------------------
    for(UInt i=0; i<receiversWithAlternatives.size(); i++)
      if(receiverAlternative(i) > 0)
      {
        receivers.push_back(receiversWithAlternatives.at(i).at(receiverAlternative(i)-1));
        if(receivers.size() >= maxStationCount)
          break;
      }
    receiversAll.insert(receiversAll.end(), receivers.begin(), receivers.end());
    logInfo<<"  "<<receivers.size()<<" of "<<stationName.size()<<" stations used"<<Log::endl;

    // tides & loading
    // ---------------
    logStatus<<"compute tides & loading"<<Log::endl;
    Vector hn, ln;
    if(!deformationName.empty())
    {
      Matrix love;
      readFileMatrix(deformationName, love);
      hn = love.column(0);
      ln = love.column(1);

      // models contain the total mass (loading mass & deformation mass effect)
      if(!potentialName.empty())
      {
        Vector kn;
        readFileMatrix(potentialName, kn);
        for(UInt n=2; n<std::min(kn.rows(), hn.rows()); n++)
          hn(n) /= (1.+kn(n));
        for(UInt n=2; n<std::min(kn.rows(), ln.rows()); n++)
          ln(n) /= (1.+kn(n));
      }
    }

    std::vector<Vector3d> positions;
    for(auto &recv : receivers)
      if(recv->isMyRank())
        positions.push_back(recv->position(0));

    Vector gravity(positions.size()); // normal gravity
    for(UInt i=0; i<gravity.size(); i++)
      gravity(i) = Planets::normalGravity(positions.at(i));

    std::vector<Rotary3d> rotEarth(times.size());
    for(UInt idEpoch=0; idEpoch<times.size(); idEpoch++)
      rotEarth.at(idEpoch) = earthRotation->rotaryMatrix(times.at(idEpoch));

    std::vector<std::vector<Vector3d>> disp(positions.size(), std::vector<Vector3d>(times.size()));
    tides->deformation(times, positions, rotEarth, earthRotation, ephemerides, gravity, hn, ln, disp);
    gravityfield->deformation(times, positions, gravity, hn, ln, disp);
    tides        = nullptr;
    gravityfield = nullptr;

    // add displacements
    UInt idx = 0;
    for(auto &recv : receivers)
      if(recv->isMyRank())
      {
        for(UInt idEpoch=0; idEpoch<times.size(); idEpoch++)
          recv->offset.at(idEpoch) += recv->global2localFrame(idEpoch).transform(disp.at(idx).at(idEpoch));
        idx++;
      }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

void GnssReceiverGeneratorStationNetwork::preprocessing(Gnss *gnss, Parallel::CommunicatorPtr comm)
{
  try
  {
    logStatus<<"init observations"<<Log::endl;
    VariableList fileNameVariableList;
    Single::forEach(receivers.size(), [&](UInt idRecv)
    {
      Parallel::peek(comm);
      if(receivers.at(idRecv)->isMyRank())
      {
        try
        {
          auto recv = receivers.at(idRecv);
          fileNameVariableList.setVariable("station", recv->name());
          std::vector<Vector3d> posApriori = recv->pos;
          if(fileNameClock.empty())
          {
            recv->pos = recv->estimateInitialClockErrorFromCodeObservations(gnss->transmitters, gnss->funcRotationCrf2Trf, gnss->funcReduceModels, huber, huberPower, FALSE/*estimateKinematicPosition*/);

            Double maxDiff = 0.;
            for(UInt i=0; i<posApriori.size(); i++)
              maxDiff = std::max(maxDiff, (recv->pos.at(i)-posApriori.at(i)).r());
            if(maxDiff > 10.0)
              logWarning<<recv->name()<<": estimated code based position differ from apriori position by "<<maxDiff%"%.2f m"s<<Log::endl;
          }
          // observation equations based on positions from code observations
          GnssReceiver::ObservationEquationList eqn(*recv, gnss->transmitters, gnss->funcRotationCrf2Trf, gnss->funcReduceModels, GnssObservation::RANGE | GnssObservation::PHASE);
          recv->pos = std::move(posApriori); // restore apriori positions

          recv->disableEpochsWithGrossCodeObservationOutliers(eqn, codeMaxPosDiff, 0.5);
          recv->createTracks(gnss->transmitters, minObsCountPerTrack);
          recv->writeTracks(fileNameTrackBefore, eqn);
          recv->cycleSlipsDetection(eqn, minObsCountPerTrack, denoisingLambda, tecWindowSize, tecSigmaFactor);
          recv->removeLowElevationTracks(eqn, elevationTrackMinimum);
          recv->trackOutlierDetection(eqn, huber, huberPower);
          recv->cycleSlipsRepairAtSameFrequency(eqn);
          recv->writeTracks(fileNameTrackAfter, eqn);

          // count epochs with observations
          UInt countEpochs = 0;
          for(UInt idEpoch=0; idEpoch<gnss->times.size(); idEpoch++)
            if(recv->useable(idEpoch))
              countEpochs++;
          if(countEpochs*recv->observationSampling < minEstimableEpochsRatio*gnss->times.size()*medianSampling(gnss->times).seconds())
            recv->disable("not enough epochs (< minEstimableEpochsRatio)");
        }
        catch(std::exception &e)
        {
          receivers.at(idRecv)->disable(e.what());
        }
      }
    });

    printPreprocessingInfos("preprocessing statistics after each step", receivers, !printInfo/*disabledOnly*/, comm);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

void GnssReceiverGeneratorStationNetwork::simulation(NoiseGeneratorPtr noiseClock, NoiseGeneratorPtr noiseObs,
                                                     Gnss *gnss, Parallel::CommunicatorPtr comm)
{
  try
  {
    logStatus<<"simulate observations"<<Log::endl;
    Single::forEach(receivers.size(), [&](UInt idRecv)
    {
      Parallel::peek(comm);
      if(receivers.at(idRecv)->isMyRank())
      {
        try
        {
          receivers.at(idRecv)->simulateObservations(noiseClock, noiseObs, gnss->transmitters,
                                                     gnss->funcRotationCrf2Trf, gnss->funcReduceModels,
                                                     minObsCountPerTrack, elevationTrackMinimum,
                                                     GnssObservation::RANGE | GnssObservation::PHASE);
        }
        catch(std::exception &e)
        {
          receivers.at(idRecv)->disable(e.what());
        }
      }
    });

    printPreprocessingInfos("simulation statistics after each step", receivers, !printInfo/*disabledOnly*/, comm);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/
