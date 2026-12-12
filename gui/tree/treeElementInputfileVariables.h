/***********************************************/
/**
* @file treeElementInputfileVariables.h
*
* @brief Read variables from another config file.
*
* @author Torsten Mayer-Guerr
* @date 2026-10-30
*/
/***********************************************/

#ifndef __GROOPSGUI__TREEELEMENTINPUTFILEVARIABLES__
#define __GROOPSGUI__TREEELEMENTINPUTFILEVARIABLES__

#include <QFileSystemWatcher>
#include "base/importGroops.h"
#include "tree/treeElementFileName.h"
#include "tree/treeElementGlobal.h"

/***** CLASS ***********************************/

class TreeElementInputfileVariables : public TreeElementFileName
{
  Q_OBJECT

  std::unique_ptr<TreeElementGlobal> treeElementVariables;
  QString                            fileName;
  QFileSystemWatcher                 fileWatcher;
  QStringList                        parentFileNames; // to avoid infinite load loop
  QString                            annotation_;

  void readConfigFile();

public:
  TreeElementInputfileVariables(Tree *tree, TreeElementComplex *parentElement_, XsdElementPtr xsdElement,
                                XmlNodePtr xmlNode, const QStringList &parentFileNames);

  QString annotation() const override {return annotation_.isEmpty() ? TreeElementFileName::annotation() : annotation_;}

  QSet<QString> updateVariables(Variables &variables, const QSet<QString> &specialVariables) override;
  bool renamedLink(const QString &oldLabel, const QString &newLabel) override;

  TreeItem *createItem(TreeItem *parent, TreeItem *after, bool isEditable) override;
  void removeItem() override;
};

/***********************************************/

#endif
