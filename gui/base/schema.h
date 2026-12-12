/***********************************************/
/**
* @file schema.h
*
* @brief XSD (XML schema) tree.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-06-10
*/
/***********************************************/

#ifndef __GROOPSGUI__SCHEMA__
#define __GROOPSGUI__SCHEMA__

#include <QStringList>
#include "base/importGroops.h"
#include "base/xml.h"

/***** TYPES ***********************************/

class   XsdElement;
class   XsdComplex;
typedef std::shared_ptr<XsdElement> XsdElementPtr;
typedef std::shared_ptr<XsdComplex> XsdComplexPtr;

/***** CLASS ***********************************/

class XsdElement
{
  XsdComplexPtr complexOwner;
  friend class Schema;

public:
  QStringList   names; // with possible renames
  QString       type, annotation, defaultValue;
  QString       version, gitHash;
  QStringList   tags, variables;
  bool          optional  = true;;
  bool          unbounded = true;;
  std::weak_ptr<XsdComplex> complex;
};

/***** CLASS ***********************************/

class XsdComplex
{
  bool isReady = false; // internal: complex pointer is set for all children?
  friend class Schema;

public:
  QString                    type;    // "choice" or "sequence"
  std::vector<XsdElementPtr> elements;

  /** @brief Return type for @p name from schema considering renames, or nullptr if not found. */
  XsdElementPtr findXsdElement(QString name) const;
};

/***** CLASS ***********************************/

/** @brief XSD (XML schema) tree. */
class Schema
{
  std::vector<XsdElementPtr> complexTypes;
  XsdElementPtr              programType;

  XsdElementPtr readElement(XmlNodePtr xmlNode, const std::map<QString, QString> &renames);
  XsdComplexPtr readComplex(XmlNodePtr xmlNode, const std::map<QString, QString> &renames);

public:
  XsdElementPtr root, loop, condition;
  QList<XsdElementPtr> programList;

  XsdElementPtr xsdElement(const QString &type)   const;
  const std::vector<XsdElementPtr> &xsdElements() const {return complexTypes;}

  /** @brief reads a GROOPS XML schema.
  * @return is a valid GROOPS XML schema. */
  bool readFile(const QString &fileName, QString &errorMessage);
};

/***********************************************/

#endif
