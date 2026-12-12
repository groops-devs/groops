/***********************************************/
/**
* @file variableCompleter.h
*
* @brief Auto completion of variables.
*
* @author Torsten Mayer-Guerr
* @date 2026-11-16
*/
/***********************************************/

#ifndef __GROOPSGUI__VARIABLECOMPLETER__
#define __GROOPSGUI__VARIABLECOMPLETER__

#include "tree/treeElement.h"

/***** CLASS ***********************************/

namespace VariableCompleter
{
  /** @brief Variables have been changed -> Search for completer and update the completion list. */
  void updateVariables(QLineEdit *lineEdit, const TreeElement::Variables &variables);

  /** @brief The text of @p lineEdit has been edited -> may open auto completion with variables.
  * Variables in @p isNumericExpr do not need brackets {}. */
  void textEdited(QLineEdit *lineEdit, const TreeElement::Variables &variables, bool isNumericExpr);
}

/***********************************************/

#endif
