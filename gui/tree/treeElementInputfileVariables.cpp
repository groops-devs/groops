/***********************************************/
/**
* @file treeElementInputfileVariables.cpp
*
* @brief Read variables from another config file.
*
* @author Torsten Mayer-Guerr
* @date 2026-10-30
*/
/***********************************************/

#include <QFileSystemWatcher>
#include "base/importGroops.h"
#include "tree/tree.h"
#include "tree/treeElement.h"
#include "tree/treeElementFileName.h"
#include "tree/treeElementGlobal.h"
#include "tree/treeElementUnknown.h"
#include "tree/treeElementLoopCondition.h"
#include "tree/treeElementInputfileVariables.h"

/***********************************************/
/***********************************************/

TreeElementInputfileVariables::TreeElementInputfileVariables(Tree *tree, TreeElementComplex *parentElement_, XsdElementPtr xsdElement,
                                                             XmlNodePtr xmlNode, const QStringList &parentFileNames)
  : TreeElementFileName(tree, parentElement_, xsdElement, QString(), xmlNode, false), parentFileNames(parentFileNames)
{
  // check state of file on disk
  connect(&fileWatcher, &QFileSystemWatcher::fileChanged, this, [this]
  {
    // many editors save by writing a new file and renaming it, the watcher then loses the file
    fileWatcher.addPath(fileName);
    readConfigFile();
    if(parentElement)
      parentElement->updateVariablesInScope();
  });
}

/***********************************************/

void TreeElementInputfileVariables::readConfigFile()
{
  try
  {
    // open config file
    // ----------------
    treeElementVariables = nullptr;
    if(fileWatcher.files().size()) fileWatcher.removePaths(fileWatcher.files());
    annotation_.clear();
    fileName = tree->addWorkingDirectory(selectedResult());
    if(selectedResult().isEmpty())
      return;
    fileWatcher.addPath(fileName);
    XmlNodePtr fileNode;
    QFile file(fileName);
    QString errorMessage;
    if(!file.open(QFile::ReadOnly | QFile::Text) || !(fileNode = XmlNode::read(&file, errorMessage)))
    {
      annotation_ = "[!]MISSING OR INVALID FILE";
      return;
    }

    // check parentFileNames (infinite circular read?)
    // -----------------------------------------------
    for(const QString &parentFileName : parentFileNames)
      if(Tree::isSameFile(parentFileName, fileName))
      {
        annotation_ = "[!]SELF-REFERENCING FILE";
        return;
      }

    // try to read config file
    // -----------------------
    XmlNodePtr xmlNodeNew = XmlNode::create("variables");
    try
    {
      std::function<void(XmlNodePtr)> getXmlChildren = [&](XmlNodePtr xmlNode)
      {
        XmlNodePtr xmlChild;
        while((xmlChild = xmlNode->getNextChild()))
        {
          QString attrText;
          readAttribute(xmlChild, "disabled", attrText);
          if(attrText == "1")
            continue;

          if(xmlChild->getName() == "global")  // read also global section
          {
            getXmlChildren(xmlChild);
            return; // stop after global
          }

           // only variables
          QString label;
          readAttribute(xmlChild, "label", label);
          if(label.isEmpty() || label.startsWith("_"))
            continue;
          writeAttribute(xmlChild, "label", label);
          xmlNodeNew->addChild(xmlChild);
        }
      };
      getXmlChildren(fileNode);

      treeElementVariables = std::make_unique<TreeElementGlobal>(tree, nullptr, nullptr, xmlNodeNew, parentFileNames+QStringList{fileName});
      treeElementVariables->_isEditable = false;
    }
    catch(std::exception &)
    {
      annotation_ = "[!]INVALID FILE";
      treeElementVariables = nullptr;
      return;
    }

    Variables varTmp = variables;
    treeElementVariables->updateVariables(varTmp, {}); // update annotation

    // recursively count elements
    std::function<bool(const TreeElement *)> hasProblems = [&](const TreeElement *element) -> bool
    {
      if(!element || element->disabled())
        return false;
      if(element->isBrokenLinked())
        return true;
      if(dynamic_cast<const TreeElementUnknown*>(element) || element->isSelectionUnknown(element->selectedIndex()))
        return true;
      if(element->annotation().startsWith("[!]"))
        return true;

      // check loop, condition, children
      if(hasProblems(element->loop))      return true;
      if(hasProblems(element->condition)) return true;
      if(dynamic_cast<const TreeElementComplex*>(element))
        for(const auto child : dynamic_cast<const TreeElementComplex*>(element)->children())
          if(hasProblems(child))
            return true;
      return false;
    };
    if(hasProblems(treeElementVariables.get()))
      annotation_ = "[!]CONTAINS BROKEN LINKS, SELF-REFERENCING FILES OR UNKNOWN ELEMENTS";

    if(item())
      treeElementVariables->createChildrenItems(item(), false/*isEditable*/);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

QSet<QString> TreeElementInputfileVariables::updateVariables(Variables &variables, const QSet<QString> &/*specialVariables*/)
{
  TreeElementFileName::updateVariables(variables, {});

  if(disabled())
  {
    fileName.clear();
    if(fileWatcher.files().size()) fileWatcher.removePaths(fileWatcher.files());
    treeElementVariables = nullptr;
  }
  else if(!Tree::isSameFile(fileName, tree->addWorkingDirectory(selectedResult())))
    readConfigFile();

  if(treeElementVariables)
    treeElementVariables->updateVariables(variables, {});

  if(item()) item()->updateValue();
  if(item()) item()->updateAnnotation(annotation());

  return QSet<QString>();
}

/***********************************************/

bool TreeElementInputfileVariables::renamedLink(const QString &oldLabel, const QString &newLabel)
{
  if(!TreeElementFileName::renamedLink(oldLabel, newLabel))
    return false;
  if(treeElementVariables)
    return treeElementVariables->renamedLink(oldLabel, newLabel);
  return true;
}

/***********************************************/

TreeItem *TreeElementInputfileVariables::createItem(TreeItem *parent, TreeItem *after, bool isEditable)
{
  TreeElementFileName::createItem(parent, after, isEditable);
  if(treeElementVariables)
    treeElementVariables->createChildrenItems(item(), false/*isEditable*/);
  return item();
}

/***********************************************/

void TreeElementInputfileVariables::removeItem()
{
  if(treeElementVariables)
    treeElementVariables->removeChildrenItems();
  TreeElementFileName::removeItem();
}

/***********************************************/
