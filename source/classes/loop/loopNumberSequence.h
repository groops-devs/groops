/***********************************************/
/**
* @file loopNumberSequence.h
*
* @brief Loop over sequence of numbers.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2017-01-27
*
*/
/***********************************************/

#ifndef __GROOPS_LOOPNUMBERSEQUENCE__
#define __GROOPS_LOOPNUMBERSEQUENCE__

// Latex documentation
#ifdef DOCSTRING_Loop
static const char *docstringLoopNumberSequence = R"(
\subsection{NumberSequence}\label{loopType:numberSequence}
Loop over sequence of numbers.
)";
#endif

/***********************************************/

#include "base/import.h"
#include "classes/loop/loop.h"

/***** CLASS ***********************************/

/** @brief Loop over sequence of numbers.
* @ingroup loopGroup
* @see Loop */
class LoopNumberSequence : public Loop
{
  std::string         nameNumber, nameIndex, nameCount;
  std::vector<Double> numbers;

public:
  LoopNumberSequence(Config &config);

  UInt count() const override {return numbers.size();}
  Bool iteration(VariableList &varList) override;
};

/***********************************************/
/***** Inlines *********************************/
/***********************************************/

inline LoopNumberSequence::LoopNumberSequence(Config &config)
{
  try
  {
    Double rangeStart, rangeEnd, sampling;

    readConfig(config, "rangeStart",         rangeStart, Config::MUSTSET,   "",           "start of range");
    readConfig(config, "rangeEnd",           rangeEnd,   Config::MUSTSET,   "",           "end of range (inclusive)");
    readConfig(config, "sampling",           sampling,   Config::MUSTSET,   "",           "sampling");
    readConfig(config, "variableLoopNumber", nameNumber, Config::OPTIONAL,  "loopNumber", "name of the variable to be replaced", {"_defineLoopVar"});
    readConfig(config, "variableLoopIndex",  nameIndex,  Config::OPTIONAL,  "",           "variable with index of current iteration (starts with zero)", {"_defineLoopVar"});
    readConfig(config, "variableLoopCount",  nameCount,  Config::OPTIONAL,  "",           "variable with total number of iterations", {"_defineLoopVar"});
    readConfigCondition(config);
    if(isCreateSchema(config)) return;

    for(UInt i=0; rangeStart+i*sampling<=rangeEnd; i++)
      numbers.push_back(rangeStart + i*sampling);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

inline Bool LoopNumberSequence::iteration(VariableList &varList)
{
  if(index() >= count())
    return FALSE;

  if(!nameNumber.empty()) varList.setVariable(nameNumber, numbers.at(index()));
  if(!nameIndex.empty())  varList.setVariable(nameIndex,  index());
  if(!nameCount.empty())  varList.setVariable(nameCount,  count());

  return checkCondition(varList);
}

/***********************************************/

#endif
