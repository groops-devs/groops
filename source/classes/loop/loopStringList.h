/***********************************************/
/**
* @file loopStringList.h
*
* @brief Loop over list of strings.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2017-01-27
*
*/
/***********************************************/

#ifndef __GROOPS_LOOPSTRINGLIST__
#define __GROOPS_LOOPSTRINGLIST__

// Latex documentation
#ifdef DOCSTRING_Loop
static const char *docstringLoopStringList = R"(
\subsection{StringList}\label{loopType:stringList}
Loop over list of strings.
)";
#endif

/***********************************************/

#include "base/import.h"
#include "classes/loop/loop.h"

/***** CLASS ***********************************/

/** @brief Loop over list of strings.
* @ingroup loopGroup
* @see Loop */
class LoopStringList : public Loop
{
  std::string              nameString, nameIndex, nameCount;
  std::vector<std::string> strings;

public:
  LoopStringList(Config &config);

  UInt count() const override {return strings.size();}
  Bool iteration(VariableList &varList) override;
};

/***********************************************/
/***** Inlines *********************************/
/***********************************************/

inline LoopStringList::LoopStringList(Config &config)
{
  try
  {
    readConfig(config, "string",             strings,    Config::OPTIONAL,  "",          "explicit list of strings");
    readConfig(config, "variableLoopString", nameString, Config::OPTIONAL, "loopString", "name of the variable to be replaced", {"_defineLoopVar"});
    readConfig(config, "variableLoopIndex",  nameIndex,  Config::OPTIONAL, "",           "variable with index of current iteration (starts with zero)", {"_defineLoopVar"});
    readConfig(config, "variableLoopCount",  nameCount,  Config::OPTIONAL, "",           "variable with total number of iterations", {"_defineLoopVar"});
    readConfigCondition(config);
    if(isCreateSchema(config)) return;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/***********************************************/

inline Bool LoopStringList::iteration(VariableList &varList)
{
  if(index() >= count())
    return FALSE;

  if(!nameString.empty()) varList.setVariable(nameString, strings.at(index()));
  if(!nameIndex.empty())  varList.setVariable(nameIndex,  index());
  if(!nameCount.empty())  varList.setVariable(nameCount,  count());

  return checkCondition(varList);
}

/***********************************************/

#endif
