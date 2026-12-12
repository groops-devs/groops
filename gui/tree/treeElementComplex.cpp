/***********************************************/
/**
* @file treeElementComplex.cpp
*
* @brief Abstract element with children (sequence or choice).
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-07
*/
/***********************************************/

#include <QtDebug>
#include <QJsonDocument>
#include <QJsonObject>
#include <QJsonArray>
#include <QLocale>
#include "base/importGroops.h"
#include "base/xml.h"
#include "base/schema.h"
#include "tree/tree.h"
#include "tree/treeItem.h"
#include "tree/treeElement.h"
#include "tree/treeElementGlobal.h"
#include "tree/treeElementAdd.h"
#include "tree/treeElementLoopCondition.h"
#include "tree/treeElementComment.h"
#include "tree/treeElementUnknown.h"
#include "tree/treeElementSimple.h"
#include "tree/treeElementComplex.h"

/***********************************************/

TreeElementComplex::TreeElementComplex(Tree *tree, TreeElementComplex *parentElement,
                                       XsdElementPtr xsdElement, const QString &defaultOverride,
                                       XmlNodePtr xmlNode, bool receiveAutoComments)
                   : TreeElement(tree, parentElement, xsdElement, defaultOverride, xmlNode),
                     receiveAutoComments(receiveAutoComments)
{
  // convert default string to QJsonObject
  if(!defaultValue.isEmpty())
  {
    QJsonDocument doc = QJsonDocument::fromJson(defaultValue.toUtf8());
    if(!doc.isNull() && doc.isObject())
      defaultObject = doc.object();
    else
      defaultObject = QJsonDocument::fromJson(QString("{\""+defaultValue+"\" : {}}").toUtf8()).object();
  }
}

/***********************************************/

TreeElementComplex::~TreeElementComplex()
{
  removeChildrenItems();
  for(auto &childdrenAtIndex : children_)
    for(auto child : childdrenAtIndex)
      delete child;
}

/***********************************************/

void TreeElementComplex::createXmlChildren(XmlNodePtr xmlNode, bool createRootEvenIfEmpty) const
{
  try
  {
    XmlNodePtr xmlChild;
    if(xmlNode && !isLinked())
      for(auto child : children())
        if((xmlChild = child->createXmlTree(createRootEvenIfEmpty)))
        {
          // write _local loops and conditions before element
          XmlAttrPtr attr = xmlChild->findAttribute("loop");
          if(attr && (attr->text == "_localLoop_"))
            xmlNode->addChild(xmlChild->getChild("loopType"));

          attr = xmlChild->findAttribute("condition");
          if(attr && (attr->text == "_localCondition_"))
            xmlNode->addChild(xmlChild->getChild("conditionType"));

          xmlNode->addChild(xmlChild);
        }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

int TreeElementComplex::addChoice(const QString &value, XsdElementPtr xsdComplex, const QJsonObject &defaultObject)
{
  try
  {
    int index = insertNewValue(value, false);
    if(index != xsdElementList.size())
      throw(Exception("lists not consistent"));
    xsdElementList.push_back(xsdComplex);
    overrideDefaultObjects.push_back(defaultObject);
    children_.push_back(QVector<TreeElement*>());
    return index;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeElementComplex::createChildrenElements(int index, XmlNodePtr xmlNode, const QStringList &parentFileNames)
{
  try
  {
    if((index < 0) || (index >= xsdElementList.size()))
      return;

    // children already created?
    if(children_[index].size())
    {
      if(xmlNode)
        throw(Exception("cannot create"));
      childSetPushAutoComments(true, index); // set autocomment for the first element
      return;
    }

    auto defaultStr = [](const QJsonValue &defaultValue) -> QString
    {
      switch(defaultValue.type())
      {
        case QJsonValue::String: return defaultValue.toString();
        case QJsonValue::Bool:   return (defaultValue.toBool() ? "1" : "0");
        case QJsonValue::Double: return QString::number(defaultValue.toDouble(), 'g', QLocale::FloatingPointShortest); // all digits
        case QJsonValue::Object: if(!defaultValue.toObject().isEmpty()) return QJsonDocument(defaultValue.toObject()).toJson(QJsonDocument::Compact); break;
        case QJsonValue::Array:  if(!defaultValue.toArray().isEmpty())  return QJsonDocument(defaultValue.toArray()).toJson(QJsonDocument::Compact);  break;
        default: break;
      }
      return QString();
    };

    // lambda function to add comments & variables inbetween
    // -----------------------------------------------------
    auto insertCommentsAndVariables = [&]()
    {
      if(!xmlNode)
        return;
      XmlNodePtr xmlChild;
      XmlAttrPtr attrLabel;
      std::list<XmlNodePtr> xmlLocals;
      for(;;)
      {
        if(!(xmlChild = xmlNode->peekNextChild()))
          break;
        if(xmlChild->getName() == "COMMENT")
          children_[index].push_back(new TreeElementComment(tree, this, xmlNode->getNextChild()->getText()));
        else if((attrLabel = xmlChild->findAttribute("label")))
        {
          xmlChild = xmlNode->getNextChild(); // remove node
          if(attrLabel->text.startsWith("_local"))
            xmlLocals.push_front(xmlChild); // _local variables (loops/conditions) are added to next element
          else
          {
            if(xmlLocals.size())
              throw(Exception("variables cannot have loops or conditions"));
            children_[index].push_back(TreeElement::newTreeElement(tree, this, tree->schema().xsdElement(xmlChild->getName()), "",
                                                                   xmlChild, false/*fillWithDefaults*/, parentFileNames));
          }
        }
        else
          break;
      }
      // add _local variables to next xml element
      if(xmlChild && xmlLocals.size())
        for(auto &xmlLocal : xmlLocals)
          xmlChild->addChild(xmlLocal, true);
    };
    // -------------------------------------------------

    if(xsdElementList[index] && !xsdElementList[index]->complex.expired())
    {
      auto xsdComplex = xsdElementList[index]->complex.lock();
      if(xsdComplex->type != "sequence")
        throw(Exception("complex must be sequence"));

      for(auto &xsdElement : xsdComplex->elements)
      {
        QJsonValue overrideDefaultValue = overrideDefaultObjects[index].value(xsdElement->names.front());

        // lambda function to add new tree element as child
        // -------------------------------------------------
        auto addNewChildElement = [&](TreeElementAdd *elementAdd, const QJsonValue &defaultValue)
        {
          insertCommentsAndVariables();
          XmlNodePtr xmlChild;
          if(xmlNode)
            xmlChild = xmlNode->getChild(xsdElement->names);

          TreeElement *treeElement;
          try
          {
            treeElement = TreeElement::newTreeElement(tree, this, xsdElement, defaultStr(defaultValue), xmlChild, !xmlNode/*fillWithDefaults*/, {});
          }
          catch(std::exception &/*e*/)
          {
            // add empty element from schema and add xmlNode as an unknown element afterwards
            treeElement = TreeElement::newTreeElement(tree, this, xsdElement, "", nullptr, !xmlNode/*fillWithDefaults*/, {});
            xmlNode->addChild(xmlChild);
          }
          treeElement->setElementAdd(elementAdd);
          children_[index].push_back(treeElement);
        };
        // -------------------------------------------------

        if(!xsdElement->unbounded)
          addNewChildElement(nullptr, overrideDefaultValue);
        else
        {
          if((overrideDefaultValue.isUndefined() || overrideDefaultValue.isNull()) && xsdElement->defaultValue.startsWith("["))
            overrideDefaultValue = QJsonDocument::fromJson(xsdElement->defaultValue.toUtf8()).array(); // catch arrays in default

          // the add element
          TreeElementAdd *elementAdd = new TreeElementAdd(tree, this, xsdElement, defaultStr(overrideDefaultValue));
          if(xmlNode)
          {
            UInt childCount = xmlNode->getChildCount(xsdElement->names);
            for(UInt i=0; i<childCount; i++)
              addNewChildElement(elementAdd, overrideDefaultValue);
          }
          else if(overrideDefaultValue.isArray()) // create multiple elements from default array
          {
            for(const auto &arrayElement : overrideDefaultValue.toArray())
              addNewChildElement(elementAdd, arrayElement);
          }
          else if(!xsdElement->optional) // not optional -> create at least one element
            addNewChildElement(elementAdd, overrideDefaultValue);

          children_[index].push_back(elementAdd);
        } // if(unbounded)
      } // for(xsdElements)
    } // if(xsdComplex)

    insertCommentsAndVariables();

    // are there unknown XML nodes?
    if(xmlNode && xmlNode->hasChildren())
      while(xmlNode->hasChildren())
        children_[index].push_back(new TreeElementUnknown(tree, this, xmlNode->getNextChild()));

    // invisible add element to be able to remove links and comments at end of list
    children_[index].push_back(new TreeElementAdd(tree, this, nullptr, "", false/*visible*/));

    childSetPushAutoComments(true, index); // set autocomment for the first element
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeElementComplex::setSelectedIndex(int index)
{
  try
  {
    TreeElement::setSelectedIndex(index);

    removeChildrenItems();
    if(isLinked())
      return;

    createChildrenElements(index, XmlNodePtr(nullptr));

    // create items
    if(item())
    {
      createChildrenItems(item(), item()->isEditable());
      item()->setExpanded(true);
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

void TreeElementComplex::updateVariablesInScope()
{
  try
  {
    // Is this a loop? -> loop variables are valid outside
    if(isActiveLoop() && parentElement)
    {
      parentElement->updateVariablesInScope();
      return;
    }

    auto variablesLocal = this->variables;
    updateVariables(variablesLocal, QSet<QString>(specialVariables));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

QSet<QString> TreeElementComplex::updateVariables(Variables &variables, const QSet<QString> &specialVariables)
{
  this->specialVariables.clear();
  if(xsdElement &&  xsdElement->variables.contains("_passSpecialVars"))
    this->specialVariables = specialVariables;
  TreeElement::updateVariables(variables, this->specialVariables);

  auto getVariableName = [](TreeElement *element, const QString &type) -> QString
  {
    if(element->disabled() || !element->label().isEmpty() || !dynamic_cast<TreeElementSimple*>(element) ||
      !element->xsdElement || !element->xsdElement->variables.contains(type))
      return QString();
    if(element->type() != "expression")
      return element->selectedResult();
    // element defines a new variable: name[=expression]
    try
    {
      bool resolved = true;
      QString name = QString::fromStdString(StringParser::parse(element->name().toStdString(), element->selectedValue().toStdString(),
                                                                element->variables.varList, resolved)).section('=', 0, 0);
      if(!resolved)
      {
        resolved = true;
        name = QString::fromStdString(StringParser::parse(element->name().toStdString(), name.toStdString(), element->variables.varList, resolved));
      }
      if(!resolved)
        return QString();
      return name;
    }
    catch(...)
    {
      return QString();
    }
  };

  // update children
  auto variablesLocal = this->variables;
  bool repeat = false;
  QSet<QString> loopVariables;
  for(auto &child : children())
  {
    QSet<QString> newLoopVariables = child->updateVariables(variablesLocal, this->specialVariables);
    for(auto &varLoop : newLoopVariables)
      variablesLocal.setVariable(varLoop, "number_", "{loopVariable}");
    loopVariables += newLoopVariables;
    // new local variable defined? "variableName..."
    if(!getVariableName(child, "_defineVar").isEmpty())
      variablesLocal.setVariable(getVariableName(child, "_defineVar"), "number_", "{localVariable}");
    // new special variable defined? "variableName..."
    if(!getVariableName(child, "_defineSpecialVar").isEmpty())
    {
      this->specialVariables += getVariableName(child, "_defineSpecialVar");
      repeat = true;
    }
  }

  // special variables may have been used previously
  if(repeat)
  {
    variablesLocal = this->variables;
    for(auto &child : children())
    {
      QSet<QString> newLoopVariables = child->updateVariables(variablesLocal, this->specialVariables);
      // new local variable defined? "variableName..."
      if(!getVariableName(child, "_defineVar").isEmpty())
        variablesLocal.setVariable(getVariableName(child, "_defineVar"), "number_", "{localVariable}");
    }
  }

  // active loop?: add loop variables
  if(!isActiveLoop())
    return QSet<QString>();
  for(auto &child : children())
    if(dynamic_cast<TreeElementSimple*>(child) && child->label().isEmpty() && !child->disabled())
      if(!getVariableName(child, "_defineLoopVar").isEmpty())
        loopVariables += getVariableName(child, "_defineLoopVar");
  return loopVariables;
}

/***********************************************/

bool TreeElementComplex::renamedLink(const QString &oldLabel, const QString &newLabel)
{
  try
  {
    if(!TreeElement::renamedLink(oldLabel, newLabel))
      return false;
    for(auto child : children())
      if(!child->renamedLink(oldLabel, newLabel))
        break;
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

class TreeElementComplex::UndoCommandOverwriteChildren : public TreeElement::UndoCommand
{
  TreeElementComplex    *elementComplex;
  int                    index;    // selected choice
  XmlNodePtr             xmlNode;  // new children, created at the first call of redo()
  QVector<TreeElement*>  children; // children not inserted in the tree (owned by this command)

public:
  UndoCommandOverwriteChildren(TreeElementComplex *treeElement, XmlNodePtr xmlNode)
    : UndoCommand(treeElement, "overwrite"), elementComplex(treeElement), index(treeElement->selectedIndex()), xmlNode(xmlNode) {}
 ~UndoCommandOverwriteChildren() {for(auto child : children) delete child;}

  void redo();
  void undo() {redo();}
};

/***********************************************/

void TreeElementComplex::UndoCommandOverwriteChildren::redo()
{
  try
  {
    // the children are exchanged, not deleted: other undo commands may refer to them
    elementComplex->removeChildrenItems();
    std::swap(children, elementComplex->children_[index]);
    if(xmlNode) // first call
      elementComplex->createChildrenElements(index, xmlNode);
    xmlNode = nullptr;
    elementComplex->childSetPushAutoComments(true, index);
    elementComplex->updateVariablesInScope();
    elementComplex->createChildrenItems(elementComplex->item(), elementComplex->item()->isEditable());
    tree->treeChanged();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeElementComplex::overwriteChildren(XmlNodePtr xmlNode)
{
  tree->undoStack->push(new UndoCommandOverwriteChildren(this, xmlNode));
}

/***********************************************/
/***********************************************/

TreeElement *TreeElementComplex::skipCommentElements(TreeElement *targetElement, int index) const
{
  if(index < 0)
    index = selectedIndex();
  if((index < 0) || (index >= children_.size()) || !children_[index].size())
    return nullptr;
  auto end  = children_[index].end();
  auto iter = std::find(children_[index].begin(), end, targetElement);
  while((iter != end) && (((*iter)->type() == "COMMENT") || !(*iter)->label().isEmpty())) // skip comment elements inbetween
    iter++;
  return (iter != end) ? *iter : nullptr;
}

/***********************************************/

void TreeElementComplex::childSetPushAutoComments(bool on, int index)
{
  if(index < 0)
    index = selectedIndex();
  if((index< 0) || (index >= children_.size()) || !children_[index].size())
    return;
  TreeElement *child = skipCommentElements(children_[index][0], index);
  if(child)
    child->setPushAutoComments(on && receiveAutoComments);
}

/***********************************************/

void TreeElementComplex::UndoCommandRemoveAddChild::redo()
{
  try
  {
    // disable auto comment of the first element (temporary)
    parent->childSetPushAutoComments(false);

    auto &children = const_cast<QVector<TreeElement*>&>(parent->children());
    if(toAdd) // add child
    {
      // find element in the list and insert
      int index = std::distance(children.begin(), std::find(children.begin(), children.end(), targetElement));
      children.insert(index, treeElement);
      treeElement->setElementAdd(addElement); // insert into the unbounded list

      // set visible and get the focus
      if(parent->item())
      {
        // find precursor item
        TreeItem *afterItem = nullptr;
        if(parent->loop      && parent->loop->item())      afterItem = parent->loop->item();
        if(parent->condition && parent->condition->item()) afterItem = parent->condition->item();
        for(int i=0; (i<children.size()) && (children[i] != treeElement); i++)
          if(children[i]->item())
            afterItem = children[i]->item();
        tree->setSelectedItem(treeElement->createItem(parent->item(), afterItem, parent->item()->isEditable()));
      }
    }
    else // remove child
    {
      // find element in the list & remove
      int index = std::distance(children.begin(), std::find(children.begin(), children.end(), treeElement));
      children.remove(index);
      addElement = treeElement->elementAdd();
      treeElement->setElementAdd(nullptr);
      treeElement->removeItem();

      if(targetElement->item())
        tree->setSelectedItem(targetElement->item());
    }

    parent->updateVariablesInScope();
    tree->treeChanged();

    // enable auto comment of the first element
    parent->childSetPushAutoComments(true);

    toAdd = !toAdd;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool TreeElementComplex::canAddChild(TreeElement *targetElement, const QString &type, const QString &label) const
{
  try
  {
    if(!targetElement || (targetElement->parentElement != this))
      throw(Exception("invalid call"));
    if(!isEditable() || type.isEmpty())
      return false;
    if(type == "COMMENT")
      return true;
    if(!label.isEmpty())
      return (tree->schema().xsdElement(type) != nullptr);
    targetElement = skipCommentElements(targetElement);
    return targetElement && (targetElement->type() == type) && targetElement->unbounded();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool TreeElementComplex::canRemoveChild(TreeElement *element) const
{
  try
  {
    if(!element || !isEditable())
      return false;
    if(element->parentElement != this)
      throw(Exception("try to remove an external child"));
    if(dynamic_cast<TreeElementAdd*>(element))
      return false;
    return element->unbounded() && (element->optional() || (element->elementAdd() && element->elementAdd()->unboundedCount > 1));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

TreeElement *TreeElementComplex::addChild(TreeElement *targetElement, const QString &type, const QString &label, XmlNodePtr xmlNode)
{
  try
  {
    if(!canAddChild(targetElement, type, label))
      return nullptr;

    TreeElement *newElement;
    if(type == "COMMENT")
    {
      newElement = new TreeElementComment(tree, this, xmlNode ? xmlNode->getText() : QString());
    }
    else if(!label.isEmpty()) // add variable
    {
      QString newLabel = label;
      if(!tree->getValidLabelDialog(tr("Add variable - GROOPS"), (xmlNode) ? xmlNode->getName() : QString(), newLabel)) // check label
        return nullptr;
      QStringList fileNames;
      if((xmlName() == "groops") || dynamic_cast<TreeElementGlobal*>(this))
        fileNames<<tree->fileName();
      newElement = TreeElement::newTreeElement(tree, this, tree->schema().xsdElement(type), "", xmlNode, !xmlNode/*fillWithDefaults*/, fileNames);
      newElement->_name  = newElement->_schemaName;
      newElement->_label = newLabel;
    }
    else
    {
      TreeElement *targetElement2 = skipCommentElements(targetElement);
      newElement = TreeElement::newTreeElement(tree, this, targetElement2->xsdElement, targetElement2->defaultValue, xmlNode, !xmlNode/*fillWithDefaults*/, {});
      newElement->_name  = newElement->_schemaName;
      newElement->_label = "";
      newElement->setElementAdd(targetElement2->elementAdd());
    }

    tree->undoStack->push(new UndoCommandRemoveAddChild(newElement, targetElement, this, true/*isAdd*/));
    return newElement;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool TreeElementComplex::removeChild(TreeElement *element)
{
  try
  {
    if(!canRemoveChild(element))
      return false;

    // find element in the list
    auto &childs = children();
    int index = std::distance(childs.begin(), std::find(childs.begin(), childs.end(), element));
    if(index+1 >= childs.size())
      throw(Exception("element not in the list or add element is missing"));

    tree->undoStack->push(new UndoCommandRemoveAddChild(element, childs[index+1], this, false/*isAdd*/));
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

class TreeElementComplex::UndoCommandMoveChild : public TreeElement::UndoCommand
{
  TreeElement *targetElement;

public:
  UndoCommandMoveChild(TreeElement *treeElement, TreeElement *targetElement)
  : UndoCommand(treeElement, "move"), targetElement(targetElement) {}
  ~UndoCommandMoveChild() {}

  void redo();
  void undo() {redo();}
};

/***********************************************/

void TreeElementComplex::UndoCommandMoveChild::redo()
{
  try
  {
    TreeElementComplex *parent = treeElement->parentElement;
    parent->childSetPushAutoComments(false); // disable auto comment of the first element (temporary)
    treeElement->removeItem();

    // find element in the list & remove
    auto &children = const_cast<QVector<TreeElement*>&>(parent->children());
    int index = std::distance(children.begin(), std::find(children.begin(), children.end(), treeElement));
    TreeElement *targetElementOld = children.at(index+1);
    children.remove(index);
    index = std::distance(children.begin(), std::find(children.begin(), children.end(), targetElement));
    children.insert(index, treeElement);
    targetElement = targetElementOld;

    parent->updateVariablesInScope();
    parent->childSetPushAutoComments(true); // enable auto comment of the first element
    tree->treeChanged();

    // set visible and get the focus
    // -----------------------------
    if(parent->item())
    {
      // find precursor item
      TreeItem *after = nullptr;
      if(parent->loop      && parent->loop->item())      after = parent->loop->item();
      if(parent->condition && parent->condition->item()) after = parent->condition->item();
      for(int i=0; i<children.size(); i++)
      {
        if(children[i] == treeElement)
          break;
        if(children[i]->item())
          after = children[i]->item();
      }
      tree->setSelectedItem(treeElement->createItem(parent->item(), after, parent->item()->isEditable()));
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool TreeElementComplex::canMoveChild(TreeElement *targetElement, TreeElement *element) const
{
  if(!targetElement || !element || (targetElement == element) || (element->parentElement != this) || (targetElement->parentElement != this))
    return false;
  if(!isEditable() || dynamic_cast<TreeElementAdd*>(element))
    return false;
  if(dynamic_cast<TreeElementComment*>(element) || !element->label().isEmpty())
    return true;
  targetElement = skipCommentElements(targetElement);
  return targetElement && element->elementAdd() && (element->elementAdd() == targetElement->elementAdd());
}

/***********************************************/

void TreeElementComplex::moveChild(TreeElement *targetElement, TreeElement *element)
{
  try
  {
    if(canMoveChild(targetElement, element))
      tree->undoStack->push(new UndoCommandMoveChild(element, targetElement));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

void TreeElementComplex::createChildrenItems(TreeItem *item, bool isEditable)
{
  try
  {
    if(!item || isLinked())
      return;
    TreeItem *after = (item->childCount()) ? dynamic_cast<TreeItem*>(item->child(item->childCount()-1)) : nullptr;
    for(auto childElement : children())
    {
      TreeItem *child = childElement->createItem(item, after, isEditable);
      if(child)
        after = child;
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeElementComplex::removeChildrenItems()
{
  try
  {
    if(item())
      item()->setExpanded(false); // hide all children

    for(auto &childdrenAtIndex : children_)
      for(auto &child : childdrenAtIndex)
        child->removeItem();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

TreeItem *TreeElementComplex::createItem(TreeItem *parent, TreeItem *after, bool isEditable)
{
  try
  {
    TreeItem *item = TreeElement::createItem(parent, after, isEditable);
    createChildrenItems(item, isEditable);
    return item;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeElementComplex::removeItem()
{
  try
  {
    removeChildrenItems();
    TreeElement::removeItem();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/
