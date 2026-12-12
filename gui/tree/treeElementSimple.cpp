/***********************************************/
/**
* @file treeElementSimple.cpp
*
* @brief Element without children.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-06-10
*/
/***********************************************/

#include <QtDebug>
#include <QJsonDocument>
#include <QJsonArray>
#include <QLocale>
#include "base/importGroops.h"
#include "tree/tree.h"
#include "tree/treeElement.h"
#include "tree/treeItem.h"
#include "tree/treeElementSimple.h"

/***********************************************/

TreeElementSimple::TreeElementSimple(Tree *tree, TreeElementComplex *parentElement, XsdElementPtr xsdElement,
                                     const QString &defaultOverride, XmlNodePtr xmlNode, bool fillWithDefaults)
  : TreeElement(tree, parentElement, xsdElement, defaultOverride, xmlNode)
{
  try
  {
    if(!isLinked())
    {
      if(xmlNode && xmlNode->hasChildren())
        throw(Exception("xml node doesn't match with schema"));
      else if(xmlNode && !xmlNode->getText().isEmpty())
        insertNewValue(xmlNode->getText(), false);
      else if(!fillWithDefaults || defaultValue.isEmpty())
        insertNewValue("", false);
    }
    if(!defaultValue.isEmpty())
    {
      // catch arrays in default
      QJsonArray defaultArray = QJsonDocument::fromJson(defaultValue.toUtf8()).array();
      if(!defaultArray.isEmpty())
        defaultValue = defaultArray.last().isDouble() ? QString::number(defaultArray.last().toDouble(), 'g', QLocale::FloatingPointShortest) : defaultArray.last().toString();
      insertNewValue(defaultValue, false);
    }

    setSelectedIndex(isLinked() ? selectedIndex() : 0);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

XmlNodePtr TreeElementSimple::createXmlTree(bool createRootEvenIfEmpty) const
{
  try
  {
    if(label().isEmpty() && selectedValue().isEmpty() && !createRootEvenIfEmpty)
       return XmlNodePtr(nullptr);
    XmlNodePtr xmlNode = TreeElement::createXmlBaseNode();
    if(!isLinked())
      xmlNode->setText(selectedValue());
    return xmlNode;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

QSet<QString> TreeElementSimple::updateVariables(Variables &variables, const QSet<QString> &specialVariables)
{
  TreeElement::updateVariables(variables, specialVariables);

  const QString resultNew = parseExpression((isLinked()) ? "{"+selectedValue()+"}" : selectedValue(), this->variables.varList);
  if((resultNew != result) && item())
    item()->updateValue();
  result = resultNew;

  if(!label().isEmpty() && !disabled()) // variable -> add to list
    variables.setVariable(label(), getLinkType(type()), isLinked() ? "{"+selectedValue()+"}" : selectedValue(), selectedResult());

  return QSet<QString>();
}

/***********************************************/

QString TreeElementSimple::parseExpression(const QString &text, const VariableList &varList) const
{
  QString result = text;
  try
  {
    bool resolved = true;
    result = QString::fromStdString(StringParser::parse(name().toStdString(), text.toStdString(), varList, resolved));
    if(!resolved)
      return text;
    if(getLinkType(type()) == "number_") // only numerical values
    {
      if(xsdElement &&  !xsdElement->variables.filter("_define").isEmpty())
        result = result.section('=', 1); // element defines a new variable: name[=expression]
      result = QString::number(ExpressionVariable::parse(result.toStdString(), varList), 'g', 8);
    }
  }
  catch(std::exception &/*e*/)
  {
  }
  return result;
}


/***********************************************/

bool TreeElementSimple::overwrite(const QString &type, XmlNodePtr xmlNode, bool contentOnly)
{
  try
  {
    if(!canOverwrite(type) || !xmlNode)
      return false;

    tree->undoStack->beginMacro("overwrite "+name());
    if(baseOverwrite(xmlNode, contentOnly))
      changeSelectedValue(xmlNode->getText());
    tree->undoStack->endMacro();
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool TreeElementSimple::renamedLink(const QString &oldLabel, const QString &newLabel)
{
  try
  {
    if(!TreeElement::renamedLink(oldLabel, newLabel))
      return false;

    // is variable hidden by loop/local variables?
    auto iter = variables.varTypesValues.constFind(oldLabel);
    if(iter != variables.varTypesValues.constEnd() && ((iter->second == "{loopVariable}") || (iter->second == "{localVariable}")))
      return true;

    // find variable with oldLabel
    QRegularExpression regExp;
    QString replaceStr;
    if((getLinkType(type()) == "number_") && xsdElement &&  !xsdElement->variables.filter("_define").isEmpty()) // element defines a new variable: name[=expression]
      regExp.setPattern("(?:=|\\G(?!^)).*?\\K\\b"+oldLabel+"\\b(?!\\s*\\()"); // match oldLabel (complete word) somwewhere after first =, that is not followed by an (
    else if(getLinkType(type()) == "number_")
      regExp.setPattern("\\b"+oldLabel+"\\b(?!\\s*\\()"); // match oldLabel (complete word) that is not followed by an (
    else if(getLinkType(type()) == "string_")
      regExp.setPattern("(?<=\\{)"+oldLabel+"\\b");       // match oldLabel (complete word) that is preceded by an {
    else
      return true;

    QString text = selectedValue();
    text.replace(regExp, newLabel);
    if(text != selectedValue()) // change?
      changeSelectedValue(text);
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
