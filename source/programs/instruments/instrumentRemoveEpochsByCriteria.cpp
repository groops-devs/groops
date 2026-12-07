/***********************************************/
/**
* @file instrumentRemoveEpochsByCriteria.cpp
*
* @brief Remove epochs through evaluating expressions
*
* @author Norbert Zehentner
* @author Beate Klinger
* @author Matthias Ellmer
* @author Andreas Kvas
* @date 2015-05-19
*
*/
/***********************************************/

// Latex documentation
#define DOCSTRING docstring
static const char *docstring = R"(
This program removes epochs from \configFile{inputfileInstrument}{instrument}
by evaluating a set of \config{removalCriteria} expressions. For the data
columns the standard data variables are available,
see~\reference{dataVariables}{general.parser:dataVariables}.
For the time column (MJD) a variable \verb|epoch| (together with \verb|epochmean|, \verb|epochmin|, \ldots)
is defined additionally.

The instrument data can be reduced by data from \configFile{inputfileInstrumentReference}{instrument}
prior to evaluation of the expressions.

To reduce the data by its median, use an expression like \verb|data1-data1mean|.
To remove epochs that deviate by more than 3 sigma use \verb|abs(data1)>3*data1std|
or \verb|abs(data0-data0median)>3*1.4826*data0mad|.

All arcs in the input instrument file are concatenated, meaning expressions
like \verb|data1mean| refer to the complete dataset. The removed epochs can be saved
in a separate \configFile{outputfileInstrumentRemovedEpochs}{instrument}.
)";

/***********************************************/

#include "programs/program.h"
#include "parser/dataVariables.h"
#include "files/fileInstrument.h"

/***** CLASS ***********************************/

/** @brief Remove epochs which meet one of several criteria.
* @ingroup programsGroup */
class InstrumentRemoveEpochsByCriteria
{
public:
  void run(Config &config, Parallel::CommunicatorPtr comm);
};

GROOPS_REGISTER_PROGRAM(InstrumentRemoveEpochsByCriteria, SINGLEPROCESS, "Remove epochs which criteria defined through expressions", Instrument)

/***********************************************/

void InstrumentRemoveEpochsByCriteria::run(Config &config, Parallel::CommunicatorPtr /*comm*/)
{
  try
  {
    FileName fileNameOut, fileNameRemovedEpochs;
    FileName fileNameIn,  fileNameRef;
    std::vector<ExpressionVariablePtr> expressions;
    Double   margin;

    readConfig(config, "outputfileInstrument",               fileNameOut,           Config::OPTIONAL, "", "all data is stored in one arc");
    readConfig(config, "outputfileInstrumentRemovedEpochs",  fileNameRemovedEpochs, Config::OPTIONAL, "", "all data is stored in one arc");
    readConfig(config, "inputfileInstrument",                fileNameIn,            Config::MUSTSET,  "", "arcs are concatenated for processing");
    readConfig(config, "inputfileInstrumentReference",       fileNameRef,           Config::OPTIONAL, "", "if given, the reference data is reduced prior to the expressions being evaluated");
    readConfig(config, "removalCriteria",                    expressions,           Config::MUSTSET,  "abs(data0-data0median) > 3*1.4826*data0mad",  "epochs are removed if one criterion evaluates true (variables: epoch..., data..)", {"_epochVars", "_dataVars"});
    readConfig(config, "margin",                             margin,                Config::DEFAULT,  "1e-5", "remove data around identified epochs (on both sides) [seconds]");
    if(isCreateSchema(config)) return;

    // ======================================================

    // read instrument data
    // --------------------
    logStatus<<"read instrument data <"<<fileNameIn<<">"<<Log::endl;
    const Arc arc = InstrumentFile::read(fileNameIn);
    Matrix data = arc.matrix();
    const std::vector<Time> times = arc.times();
    if(data.columns()<2)
      throw(Exception("input file <"+fileNameIn.str()+"> does not have enough columns (Found: "+data.columns()%"%i)."s));


    // reduce reference data
    // ---------------------
    if(!fileNameRef.empty())
    {
      logStatus<<"read reference data <"<<fileNameRef<<">"<<Log::endl;
      const Arc arcRef = InstrumentFile::read(fileNameRef);
      Arc::checkSynchronized({arc, arcRef});

      // Reduce reference data
      Matrix reference = arcRef.matrix();
      if(reference.columns() != data.columns())
        throw(Exception("Reference file <"+fileNameRef.str()+"> has incompatible number of data columns with data file <"+fileNameIn.str()+"> ("+ reference.columns() % "%i vs "s + data.columns() % "%i )."s));
      axpy(-1., reference.column(1, reference.columns()-1), data.column(1, data.columns()-1) );
    }
    // Remove time column
    data = data.column(1, data.columns()-1);

    // ======================================================

    // initialize data variables
    // -------------------------
    VariableList varList;
    addDataVariables("epoch", times, varList);
    addDataVariables(data, varList);
    for(UInt i=0; i<expressions.size(); i++)
      expressions.at(i)->simplify(varList);

    // criteria evaluation
    // -------------------
    std::vector<Time> timesRemove;
    logStatus<<"evaluate criteria"<<Log::endl;
    Single::forEach(data.rows(), [&](UInt idEpoch)
    {
      evaluateDataVariables(data, idEpoch, varList);
      varList.setVariable("epoch", times.at(idEpoch).mjd());
      for(UInt i=0; i<expressions.size(); i++)
        if(expressions.at(i)->evaluate(varList))
        {
          timesRemove.push_back(arc.at(idEpoch).time);
          break;
        }
    });

    // ======================================================

    // remove epochs within buffer
    // ---------------------------
    Arc arcNew, arcEpochsForRemoval;
    if(timesRemove.size())
    {
      logStatus<<"remove epochs (+/- "<<margin<<" sec) from instrument data"<<Log::endl;
      UInt idxTime = 0;
      Single::forEach(arc.size(), [&](UInt i)
      {
        while((idxTime < timesRemove.size()) && ((timesRemove.at(idxTime)-arc.at(i).time).seconds() < -margin))
          idxTime++;
        if((idxTime >= timesRemove.size()) || ((timesRemove.at(idxTime)-arc.at(i).time).seconds() > +margin))
          arcNew.push_back(arc.at(i));
        else
          arcEpochsForRemoval.push_back(arc.at(i));
      });
    }
    else
    {
      arcNew = arc;
    }

    logInfo<<"  "<<arcEpochsForRemoval.size()<<" epochs meet criteria"<<Log::endl;
    logInfo<<"  "<<arc.size()-arcNew.size()<<" epochs removed"<<Log::endl;

    // ======================================================

    // save file
    // ---------
    if((!fileNameOut.empty()) && ((timesRemove.size()!=0) || (fileNameIn.str() != fileNameOut.str())))
    {
      logStatus<<"write instrument data to file <"<<fileNameOut<<">"<<Log::endl;
      InstrumentFile::write(fileNameOut, arcNew);
      Arc::printStatistics(arcNew);
    }
    if(!fileNameRemovedEpochs.empty())
    {
      logStatus<<"write removed epochs to file <"<<fileNameRemovedEpochs<<">"<<Log::endl;
      InstrumentFile::write(fileNameRemovedEpochs, arcEpochsForRemoval);
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/
