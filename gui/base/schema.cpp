/***********************************************/
/**
* @file schema.cpp
*
* @brief XSD (XML schema) tree.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-06-10
*/
/***********************************************/

#include <QTextStream>
#include <QFile>
#include "base/importGroops.h"
#include "base/xml.h"
#include "schema.h"

/***********************************************/

XsdElementPtr XsdComplex::findXsdElement(QString name) const
{
  auto iter = std::find_if(elements.begin(), elements.end(), [&](XsdElementPtr element) {return element->names.contains(name);});
  if(iter == elements.end())
    return nullptr;
  return *iter;
}

/***********************************************/
/***********************************************/

XsdElementPtr Schema::xsdElement(const QString &type) const
{
  auto iter = std::find_if(complexTypes.begin(), complexTypes.end(), [&](XsdElementPtr e) {return e->names.contains(type);});
  if(iter == complexTypes.end())
    return nullptr;
  return *iter;
}

/***********************************************/

static QStringList nameList(const QString &name, const std::map<QString, QString> &renames)
{
  QStringList nameList(name);
  auto findRename = [&](const QString name){return std::find_if(renames.begin(), renames.end(), [&](auto pair){return pair.second == name;});};
  auto iterRenames = findRename(nameList.back());
  while((iterRenames != renames.end()) && !nameList.contains(iterRenames->first))
  {
    nameList.push_back(iterRenames->first);
    iterRenames = findRename(nameList.back());
  }
  return nameList;
}

/***********************************************/

// annotation, tags, and renames
static std::map<QString, QString> readAnnotation(XsdElementPtr element, XmlNodePtr xmlNode)
{
  try
  {
    std::map<QString, QString> renames;
    XmlNodePtr child = xmlNode->getChild("xs:annotation");
    if(!child)
      return renames;

    if(XmlNodePtr doc = child->getChild("xs:documentation"))
      element->annotation = doc->getText();

    while(XmlNodePtr appinfo=child->getChild("xs:appinfo"))
    {
      while(XmlNodePtr node=appinfo->getNextChild())
      {
        if(node->getName() == "default")
          element->defaultValue = node->getText();
        if(node->getName() == "version")
          element->version = node->getText();
        if(node->getName() == "gitHash")
          element->gitHash = node->getText();
        if(node->getName() == "tag")
          element->tags.append(node->getText());
        if(node->getName() == "variable")
          element->variables.append(node->getText());
        if(node->getName() == "rename")
        {
          const QStringList splits = node->getText().split(" = ", Qt::SkipEmptyParts);
          if(splits.size() >= 2) // format: "oldName = newName"
            renames[splits[0]] = splits[1];
        }
      }

      // old schema (before 2026-11)
      const QStringList splits = appinfo->getText().split(" ", Qt::SkipEmptyParts);
      if((splits.size() >= 4) && (splits[0] == "rename:") && (splits[2] == "=")) // format: "rename: oldName = newName"
        renames[splits[1]] = splits[3];
      else if((splits.size() >= 2) && (splits[0] == "tag:")) // format: "tag: name"
        element->tags.append(splits[1]);
      else if((splits.size() >= 2) && (splits[0] == "variable:"))
        element->variables.append(splits[1]);
    }

    return renames;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool Schema::readFile(const QString &fileName, QString &errorMessage)
{
  auto error = [&](const QString &text)
  {
    complexTypes.clear();
    programList.clear();
    root = loop = condition = nullptr;
    errorMessage = text;
    return false;
  };

  try
  {
    complexTypes.clear();
    programList.clear();
    root = loop = condition = nullptr;
    if(fileName.isEmpty())
      return error("empty file name");

    QFile file(fileName);
    if(!file.open(QFile::ReadOnly | QFile::Text))
      return error(file.errorString());
    XmlNodePtr xmlNode = XmlNode::read(&file, errorMessage);
    if(!xmlNode)
      return error(errorMessage);

    // read root element
    // -----------------
    std::map<QString, QString> classRenames;
    while(XmlNodePtr xmlElement = xmlNode->getChild("xs:element"))
    {
      QString name;
      readAttribute (xmlElement, "name", name);
      if(name != "groops")
        continue;
      root = std::make_shared<XsdElement>();
      root->names     = QStringList(name);
      root->type      = name;
      root->optional  = false;
      root->unbounded = false;
      // annotation, tags, and renames
      std::map<QString, QString> renames = readAnnotation(root, xmlElement);
      // sequence
      if(XmlNodePtr complex = xmlElement->getChild("xs:complexType"))
        if(XmlNodePtr sequence = complex->getChild("xs:sequence"))
        {
          root->complex = root->complexOwner = std::make_shared<XsdComplex>();
          root->complexOwner->type = "sequence";
          while(XmlNodePtr child = sequence->getChild("xs:element"))
          {
            readAttribute (child, "name", name);
            writeAttribute(child, "name", name);
            if(name == "global")
            {
              auto global = std::make_shared<XsdElement>();
              global->names     = QStringList(name);
              global->type      = name;
              global->optional  = false;
              global->unbounded = false;
              classRenames = readAnnotation(global, child); // annotation, tags, and renames
              global->complex = global->complexOwner = std::make_shared<XsdComplex>();
              global->complexOwner->type = "sequence";
              root->complexOwner->elements.push_back(global);
            }
            else
              root->complexOwner->elements.push_back(readElement(child, renames));
          }
        }
    }
    if(!root || !root->complexOwner)
      return error("root element not found");

    // old schema (before 2026-11)
    while(XmlNodePtr xmlSimple = xmlNode->getChild("xs:simpleType"))
    {
      QString name;
      readAttribute(xmlSimple, "name", name);
      complexTypes.push_back(std::make_shared<XsdElement>());
      complexTypes.back()->names = QStringList{name};
      complexTypes.back()->type  = name;
    }

    // read ComplexTypes
    // -----------------
    while(XmlNodePtr child = xmlNode->getChild("xs:complexType"))
    {
      QString name;
      readAttribute(child, "name", name);
      if(name.isEmpty())
        throw(Exception("xs:element without name"));
      if((name == "linkedElementType") || (name == "linkedVariableType"))
        continue;

      XsdElementPtr element = std::make_shared<XsdElement>();
      element->names    = nameList(name, classRenames);
      element->type     = name;
      auto childRenames = readAnnotation(element, child);

      // not simple types like int, string, ....
      if(!child->getChild("xs:simpleContent"))
        element->complex = element->complexOwner = readComplex(child, childRenames);
      complexTypes.push_back(element);
    }

    // set recursively pointer to the complex types
    // --------------------------------------------
    std::function<void(XsdElementPtr)> setComplexPointer = [&](XsdElementPtr element)
    {
      if(element->complex.expired())
      {
        auto iter = std::find_if(complexTypes.begin(), complexTypes.end(),
                                 [&](const auto &child) {return child->names.front() == element->type;});
        if(iter != complexTypes.end())
          element->complex = (*iter)->complex.lock();
      }
      if(!element->complex.expired() && (!element->complex.lock()->isReady))
      {
        element->complex.lock()->isReady = true;
        for(auto &child : element->complex.lock()->elements)
          setComplexPointer(child);
      }
    };
    setComplexPointer(root);

    // remove programs from complex and fill programList
    // -------------------------------------------------
    auto iter = std::find_if(complexTypes.begin(), complexTypes.end(), [&](XsdElementPtr e)
                            {return e->names.contains("programType");});
    if(iter == complexTypes.end())
      return error("'programType' not found");
    for(auto program : (*iter)->complex.lock()->elements)
       programList.push_back(program);
    programType = *iter;
    complexTypes.erase(iter);

    loop      = xsdElement("loopType");
    condition = xsdElement("conditionType");
    if(!loop || !condition)
      return error("'loopType' or 'conditionType' not found");

    return true;
  }
  catch(std::exception &e)
  {
    return error(QString::fromStdString(e.what()));
  }
}

/***********************************************/

XsdElementPtr Schema::readElement(XmlNodePtr xmlNode, const std::map<QString, QString> &renames)
{
  try
  {
    // read name
    QString name;
    readAttribute(xmlNode, "name", name);
    if(name.isEmpty())
      throw(Exception("xs:element without name"));
    XsdElementPtr element = std::make_shared<XsdElement>();
    element->names = nameList(name, renames);

    // attributes
    QString minOccurs, maxOccurs;
    readAttribute(xmlNode, "type",      element->type); // old schema (before 2026-11)
    readAttribute(xmlNode, "default",   element->defaultValue);
    readAttribute(xmlNode, "minOccurs", minOccurs);
    readAttribute(xmlNode, "maxOccurs", maxOccurs);
    element->optional  = (minOccurs == "0");
    element->unbounded = (maxOccurs == "unbounded");

    // annotation, tags, and renames
    std::map<QString, QString> childRenames = readAnnotation(element, xmlNode);

    // read alternatives: linkedElementType or type
    if(xmlNode->getChild("xs:alternative"))
      if(XmlNodePtr alternative = xmlNode->getChild("xs:alternative"))
        readAttribute(alternative, "type", element->type);

    // sequence or choice?
    if(XmlNodePtr complex = xmlNode->getChild("xs:complexType"))
    {
      element->complex = element->complexOwner = readComplex(complex, childRenames);

      if(element->type.isEmpty()) // create unique identifier
      {
        QTextStream ss(&element->type);
        ss<<element->complexOwner->type<<"Start-";
        for(auto child : element->complexOwner->elements)
          ss<<child->type<<"-";
        ss<<element->complexOwner->type<<"End";
      }
    }

    return element;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

XsdComplexPtr Schema::readComplex(XmlNodePtr xmlNode, const std::map<QString, QString> &renames)
{
  try
  {
    XmlNodePtr sequence = xmlNode->getChild("xs:sequence");
    XmlNodePtr choice   = xmlNode->getChild("xs:choice");
    if(!sequence && !choice)
      throw(Exception("xs:complex must contain xs:sequence or xs:choice"));

    XsdComplexPtr complex = std::make_shared<XsdComplex>();
    complex->type = (sequence) ? "sequence" : "choice";
    while(XmlNodePtr child = ((sequence) ? sequence : choice)->getChild("xs:element"))
      complex->elements.push_back(readElement(child, renames));

    return complex;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
