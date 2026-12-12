/***********************************************/
/**
* @file treeElementAdd.cpp
*
* @brief The add element for unbounded elements.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-07
*/
/***********************************************/

#include <QPushButton>
#include "base/importGroops.h"
#include "tree/tree.h"
#include "tree/treeElementGlobal.h"
#include "tree/treeElementProgram.h"
#include "tree/treeElementAdd.h"
#include "addVariableDialog/addVariableDialog.h"

/***********************************************/

TreeElementAdd::TreeElementAdd(Tree *tree, TreeElementComplex *parentElement, XsdElementPtr xsdElement,
                               const QString &defaultOverride, bool visible)
  : TreeElement(tree, parentElement, xsdElement, defaultOverride, XmlNodePtr(nullptr)), unboundedCount(0), visible(visible)
{
  try
  {
    setSelectedIndex(insertNewValue("...", false));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

TreeItem *TreeElementAdd::createItem(TreeItem *parent, TreeItem *after, bool isEditable)
{
  try
  {
    if(!visible || !isEditable)
      return nullptr;
    return TreeElement::createItem(parent, after, isEditable);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

QWidget *TreeElementAdd::createEditor()
{
  try
  {
    // create Pushbutton
    QPushButton *pushButton = new QPushButton(QIcon(":/icons/scalable/edit-add.svg"), tr("&Add"), tree);
    pushButton->setDefault(true);

    // signals and slots connections
    connect(pushButton, &QPushButton::clicked, this, &TreeElementAdd::pushButtonClicked);

    return pushButton;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeElementAdd::pushButtonClicked()
{
  try
  {
    if(dynamic_cast<TreeElementGlobal*>(parentElement))
      parentElement->addChild(this, "", "", XmlNodePtr(nullptr));
    else if(parentElement)
      parentElement->addChild(this, type(), "", XmlNodePtr(nullptr));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/
