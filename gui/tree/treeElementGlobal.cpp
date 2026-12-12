/***********************************************/
/**
* @file treeElementGlobal.cpp
*
* @brief The global element.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-07-10
*/
/***********************************************/

#include <QtDebug>
#include <QInputDialog>
#include "addVariableDialog/addVariableDialog.h"
#include "base/importGroops.h"
#include "tree/tree.h"
#include "tree/treeElement.h"
#include "tree/treeElementAdd.h"
#include "tree/treeElementComplex.h"
#include "tree/treeElementGlobal.h"

/***********************************************/

TreeElementGlobal::TreeElementGlobal(Tree *tree, TreeElementComplex *parentElement, XsdElementPtr xsdElement,
                                     XmlNodePtr xmlNode, const QStringList &parentFileNames)
  : TreeElementComplex(tree, parentElement, xsdElement, "", xmlNode, false/*receiveAutoComments*/)
{
  try
  {
    if(isLinked())
      throw(Exception("global cannot be linked"));

    addChoice("", nullptr/*xsdElement*/, QJsonObject());
    if(xmlNode)
      createChildrenElements(0, xmlNode, parentFileNames);     // add children
    // the add element
    children_[0].push_back(new TreeElementAdd(tree, this, xsdElement, "", true/*visible*/));
    setSelectedIndex(0);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

XmlNodePtr TreeElementGlobal::createXmlTree(bool /*createRootEvenIfEmpty*/) const
{
  try
  {
    XmlNodePtr xmlNode = createXmlBaseNode();
    if(!isLinked())
      createXmlChildren(xmlNode, true/*createRootEvenIfEmpty*/);
    return xmlNode;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

void TreeElementGlobal::updateVariablesInScope()
{
  try
  {
    if(parentElement)
      parentElement->updateVariablesInScope(); // global variables are valid globally
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

QSet<QString> TreeElementGlobal::updateVariables(Variables &variables, const QSet<QString> &/*specialVariables*/)
{
  try
  {
    TreeElement::updateVariables(variables, {});

    // as the order is irrelevant -> add all variables/links before updates
    for(auto child : children())
      if(!child->label().isEmpty() && !child->disabled())
      {
        variables.linkTypes[child->label()] = getLinkType(child->type());
        if(!dynamic_cast<TreeElementComplex*>(child))
          variables.setVariable(child->label(), getLinkType(child->type()), child->isLinked() ? "{"+child->selectedValue()+"}" : child->selectedValue());
      }

    for(auto child : children())
      child->updateVariables(variables, {});

    return QSet<QString>();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

bool TreeElementGlobal::canAddChild(TreeElement */*targetElement*/, const QString &type, const QString &/*label*/) const
{
  return isEditable() && (type.isEmpty() || (type == "COMMENT") || tree->schema().xsdElement(type));
}

/***********************************************/

TreeElement *TreeElementGlobal::addChild(TreeElement *targetElement, const QString &type, const QString &label, XmlNodePtr xmlNode)
{
  try
  {
    if(!canAddChild(targetElement, type, label))
      return nullptr;

    if(type == "COMMENT")
      return TreeElementComplex::addChild(targetElement, type, "", xmlNode);

    QString newLabel = label;
    QString newType  = type;
    if(newType.isEmpty())
    {
      AddVariableDialog dialog(tree, "", "", true/*disablePlace*/, dynamic_cast<TreeElementAdd*>(targetElement)/*disableCreateLink*/, tree);
      if(!dialog.exec())
        return nullptr;
      newLabel = dialog.label();
      newType  = dialog.type();
    }
    if(!tree->getValidLabelDialog(tr("Add global element - GROOPS"), newLabel, newLabel)) // check label
      return nullptr;

    if(xmlNode)
    {
      xmlNode->setName(newType);
      // remove loop, condition, ...
      QString loopLabel, conditionLabel, tmp;
      readAttribute(xmlNode, "label",     tmp);
      readAttribute(xmlNode, "disabled",  tmp);
      readAttribute(xmlNode, "loop",      loopLabel);
      readAttribute(xmlNode, "condition", conditionLabel);
      if(loopLabel      == "_localLoop_")      xmlNode->getChild("loopType");
      if(conditionLabel == "_localCondition_") xmlNode->getChild("conditionType");
      writeAttribute(xmlNode, "label", newLabel);
    }

    return TreeElementComplex::addChild(targetElement, newType, newLabel, xmlNode);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
