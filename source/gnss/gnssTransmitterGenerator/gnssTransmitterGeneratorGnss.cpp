/***********************************************/
/**
* @file gnssTransmitterGeneratorGnss.cpp
*
* @brief Provides a list of GNSS transmitters.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2021-02-25
*
*/
/***********************************************/

#include "base/import.h"
#include "base/polynomial.h"
#include "inputOutput/logging.h"
#include "files/fileGnssAntennaDefinition.h"
#include "files/filePlatform.h"
#include "files/fileGnssSignalBias.h"
#include "files/fileInstrument.h"
#include "files/fileStringTable.h"
#include "gnss/gnssTransmitter.h"
#include "gnss/gnssTransmitterGenerator/gnssTransmitterGeneratorGnss.h"

/***********************************************/

GnssTransmitterGeneratorGnss::GnssTransmitterGeneratorGnss(Config &config)
{
  try
  {
    std::string choice;

    renameDeprecatedConfig(config, "inputfileAntennaDefintion", "inputfileAntennaDefinition", date2time(2026, 5, 27));
    renameDeprecatedConfig(config, "inputfileSignalDefintion", "inputfileSignalDefinition",   date2time(2026, 5, 27));

    readConfig(config, "inputfileTransmitterList",   fileNamesTransmitterList, Config::MUSTSET,  "{groopsDataDir}/gnss/transmitter/transmitterList.gps.txt", "string list of PRNs, defines loop variable {prn}");
    readConfig(config, "inputfileTransmitterInfo",   fileNameTransmitterInfo,  Config::MUSTSET,  "{groopsDataDir}/gnss/transmitter/transmitterInfo/igs/igs20/transmitterInfo_igs20.{prn}.xml", "platform file, loop variable {prn}", {"prn"});
    readConfig(config, "inputfileAntennaDefinition", fileNameAntennaDef,       Config::MUSTSET,  "{groopsDataDir}/gnss/transmitter/antennaDefinition/igs/igs20/antennaDefinition_igs20.dat", "phase centers and variations (ANTEX like)");
    if(readConfigChoice(config, "noAntennaPatternFound", choice, Config::MUSTSET, "useNearestFrequency", "what should happen is no antenna pattern is found for an observation"))
    {
      if(readConfigChoiceElement(config, "ignoreObservation",   choice, "ignore observation if no matching pattern is found"))
        noPatternFoundAction = GnssAntennaDefinition::NoPatternFoundAction::IGNORE_OBSERVATION;
      if(readConfigChoiceElement(config, "useNearestFrequency", choice, "use pattern of nearest frequency if no matching pattern is found"))
        noPatternFoundAction = GnssAntennaDefinition::NoPatternFoundAction::USE_NEAREST_FREQUENCY;
      if(readConfigChoiceElement(config, "throwException",      choice, "throw exception if no matching pattern is found"))
        noPatternFoundAction = GnssAntennaDefinition::NoPatternFoundAction::THROW_EXCEPTION;
      endChoice(config);
    }
    readConfig(config, "inputfileSignalDefinition",    fileNameSignalDef,   Config::OPTIONAL, "{groopsDataDir}/gnss/transmitter/signalDefinition/signalDefinition.xml", "transmitted signal types");
    readConfig(config, "inputfileClockFrequencyScale", fileNameScale,       Config::OPTIONAL, "",                                 "loop variable: {prn}", {"prn"});
    readConfig(config, "inputfileOrbit",               fileNameOrbit,       Config::MUSTSET,  "orbit_{loopTime:%D}.{prn}.dat",    "loop variable: {prn}", {"prn"});
    readConfig(config, "inputfileAttitude",            fileNameAttitude,    Config::MUSTSET,  "attitude_{loopTime:%D}.{prn}.dat", "loop variable: {prn}", {"prn"});
    readConfig(config, "inputfileClock",               fileNameClock,       Config::MUSTSET,  "clock_{loopTime:%D}.{prn}.dat",    "loop variable: {prn}", {"prn"});
    readConfig(config, "interpolateClock",             interpolateClock,    Config::DEFAULT,  "1", "linear interpolation of missing epochs");
    readConfig(config, "interpolationDegree",          interpolationDegree, Config::DEFAULT,  "7", "for orbit interpolation and velocity calculation");
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

void GnssTransmitterGeneratorGnss::init(const std::vector<Time> &times, std::vector<GnssTransmitterPtr> &transmitters)
{
  try
  {
    logStatus<<"init transmitters"<<Log::endl;

    // read antenna definition
    std::vector<GnssAntennaDefinitionPtr> antennaDefList;
    readFileGnssAntennaDefinition(fileNameAntennaDef, antennaDefList);

    // read receiver definition
    std::vector<GnssReceiverDefinitionPtr> signalDefList;
    if(!fileNameSignalDef.empty())
      readFileGnssReceiverDefinition(fileNameSignalDef, signalDefList);

    std::vector<std::string> transmitterList;
    for(const auto &fileNameTransmitterList : fileNamesTransmitterList)
    {
      std::vector<std::string> list;
      readFileStringList(fileNameTransmitterList, list);
      transmitterList.insert(transmitterList.end(), list.begin(), list.end());
    }
    VariableList fileNameVariableList;
    UInt countTrans = 0;
    for(const std::string &prn : transmitterList)
    {
      try
      {
        fileNameVariableList.setVariable("prn", prn);

        Platform platform;
        readFilePlatform(fileNameTransmitterInfo(fileNameVariableList), platform);
        platform.name = prn;
        platform.fillGnssAntennaDefinition(antennaDefList);
        platform.fillGnssReceiverDefinition(signalDefList);
        Vector useableEpochs(times.size(), TRUE);

        // read orbit
        // ----------
        std::vector<Time> timesPosVel;
        Matrix            pos, vel;
        try
        {
          const OrbitArc arc = InstrumentFile::read(fileNameOrbit(fileNameVariableList));
          timesPosVel = arc.times();
          const Matrix data = arc.matrix();
          pos = data.column(1, 3);
          vel = data.column(4, 3);
          // check possible data gaps
          Polynomial polynomial(timesPosVel, interpolationDegree, FALSE/*throwException*/);
          const Vector useable = polynomial.interpolate(times, Vector(pos.rows()));
          for(UInt idEpoch=0; idEpoch<useable.rows(); idEpoch++)
            if(std::isnan(useable(idEpoch)))
              useableEpochs(idEpoch) = FALSE;
        }
        catch(std::exception &/*e*/)
        {
          logWarningOnce<<"Unable to read orbit file <"<<fileNameOrbit(fileNameVariableList)<<">, disabling transmitter."<<Log::endl;
          continue;
        }

        // read attitude
        // -------------
        std::vector<Transform3d> crf2srf(times.size());
        try
        {
          const StarCameraArc arc = InstrumentFile::read(fileNameAttitude(fileNameVariableList));
          Polynomial polynomial(arc.times(), interpolationDegree, FALSE/*throwException*/);
          const Matrix quaternion = polynomial.interpolate(times, arc.matrix().column(1, 4));
          for(UInt idEpoch=0; idEpoch<quaternion.rows(); idEpoch++)
            if(!std::isnan(quaternion(idEpoch,0)))
              crf2srf.at(idEpoch) = inverse(Rotary3d(quaternion.row(idEpoch).trans()/norm(quaternion.row(idEpoch))));
            else
              useableEpochs(idEpoch) = FALSE;
        }
        catch(std::exception &/*e*/)
        {
          logWarningOnce<<"Unable to read attitude file <"<<fileNameAttitude(fileNameVariableList)<<">, disabling transmitter."<<Log::endl;
          continue;
        }

        // satellite clocks
        // ----------------
        std::vector<Double> clock;
        try
        {
          const MiscValueArc arc = InstrumentFile::read(fileNameClock(fileNameVariableList));
          Polynomial polynomial(arc.times(), 1, FALSE/*throwException*/); // linear interpolation
          if(!interpolateClock)
            polynomial.init(arc.times(), 0, FALSE/*throwException*/, FALSE/*leastSquares*/, -1, 0);
          clock = Vector(polynomial.interpolate(times, arc.matrix().column(1)));
          for(UInt idEpoch=0; idEpoch<clock.size(); idEpoch++)
            if(std::isnan(clock.at(idEpoch)))
            {
              useableEpochs(idEpoch) = FALSE;
              clock.at(idEpoch) = 0.; // to prevent NAN propagation when using parametrization clocksModel
            }
        }
        catch(std::exception &/*e*/)
        {
          logWarningOnce<<"Unable to read clock file <"<<fileNameClock(fileNameVariableList)<<">, disabling transmitter."<<Log::endl;
          continue;
        }

        // scale factor
        // ------------
        std::vector<Double> scale(times.size(), 1.);
        if(!fileNameScale.empty())
        {
          try
          {
            const MiscValueArc arc = InstrumentFile::read(fileNameScale(fileNameVariableList));
            Polynomial polynomial(arc.times(), 1, FALSE/*throwException*/); // linear interpolation
            scale = Vector(polynomial.interpolate(times, arc.matrix().column(1)));
            for(UInt idEpoch=0; idEpoch<scale.size(); idEpoch++)
              if(std::isnan(scale.at(idEpoch)))
                scale.at(idEpoch) = 1.; // to prevent NAN propagation when using parametrization clocksModel
          }
          catch(std::exception &/*e*/)
          {
            logWarningOnce<<"Unable to read scale file <"<<fileNameScale(fileNameVariableList)<<">, ignoring."<<Log::endl;
            scale = std::vector<Double>(times.size(), 1.);
          }
        }

        // test completeness of antennas
        for(const auto &instrument : platform.equipments)
        {
          auto antenna = std::dynamic_pointer_cast<PlatformGnssAntenna>(instrument);
          if(antenna && antenna->timeEnd >= times.front() && antenna->timeStart < times.back() && !antenna->antennaDef)
            logWarningOnce<<platform.markerName<<"."<<platform.markerNumber<<": No antenna definition found for "<<antenna->str()<<Log::endl;
        }

        std::vector<Vector3d>    offset(times.size());
        std::vector<Transform3d> srf2arf(times.size());
        for(UInt idEpoch=0; idEpoch<times.size(); idEpoch++)
          if(useableEpochs(idEpoch))
          {
            auto antenna = platform.findEquipment<PlatformGnssAntenna>(times.at(idEpoch));
            if(antenna && antenna->antennaDef)
            {
              offset.at(idEpoch)  = antenna->position - platform.referencePoint(times.at(idEpoch));
              srf2arf.at(idEpoch) = antenna->local2antennaFrame;
            }
            else
              useableEpochs(idEpoch) = FALSE;
          }

        // test useable
        // ------------
        const UInt countUseableEpochs = static_cast<UInt>(sum(useableEpochs));
        if(!countUseableEpochs)
        {
          logWarningOnce<<platform.markerName<<"."<<platform.markerNumber<<": No usable epochs, disabling transmitter."<<Log::endl;
          continue;
        }
        if(countUseableEpochs < useableEpochs.rows())
          logWarningOnce<<platform.markerName<<"."<<platform.markerNumber<<": "<<useableEpochs.rows()-countUseableEpochs<<" epochs disabled due to missing orbit/attitude/clock data"<<Log::endl;

        transmitters.push_back(std::make_shared<GnssTransmitter>(GnssType("***"+platform.markerNumber), platform, noPatternFoundAction,
                                                                 useableEpochs, clock, scale, offset, crf2srf, srf2arf, timesPosVel, pos, vel, interpolationDegree));
        countTrans++;
      }
      catch(std::exception &e)
      {
        logWarningOnce<<"Unable to initialize satellite: "<<e.what()<<Log::endl;
      }
    } // for(idTrans)

    if(!countTrans)
    {
      fileNameVariableList.setVariable("prn", "***");
      logWarningOnce<<"Initialization of all satellites failed. Wrong file name <"<<fileNameOrbit(fileNameVariableList)<<">?"<<Log::endl;
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/
