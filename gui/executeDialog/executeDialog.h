/***********************************************/
/**
* @file executeDialog.h
*
* @brief Execute dialog.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-13
*/
/***********************************************/

#ifndef __GROOPSGUI__EXECUTEDIALOG__
#define __GROOPSGUI__EXECUTEDIALOG__

#include <QDialog>
#include <QList>
#include <QSettings>
#include "base/importGroops.h"

/***** TYPES ***********************************/

namespace Ui
{
  class ExecuteDialog;
}

class QTreeWidgetItem;
class QAbstractButton;
class Tree;
class TreeElement;
class TreeElementComplex;

/***** CLASS ***********************************/

class ExecuteDialog : public QDialog
{
  Q_OBJECT

  std::unique_ptr<Ui::ExecuteDialog> ui;
  Tree                   *tree;
  QSettings               settings;
  QStringList             commandList;
  QList<TreeElement*>     programList;
  QList<QTreeWidgetItem*> itemList;

public:
  ExecuteDialog(Tree *tree, QWidget *parent=nullptr);
 ~ExecuteDialog();

  /** @brief Saves size and position of the window, called by accept() and reject(). */
  void done(int result) override;

public slots:
  void commandIndexChanged(int index);
  void processesChanged(int i);
  void editCommand();
  void toggleLogfile();
  void browseLogfile();
  void clickedAll();
  void clickedNone();
  bool clickedApply();
  void clickedStdBox(QAbstractButton *button);

private:
  void addChildren(QTreeWidgetItem *parentItem, TreeElementComplex *parentElement);
};

/***********************************************/

#endif
