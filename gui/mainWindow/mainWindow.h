/***********************************************/
/**
* @file mainWindow.h
*
* @brief The main window.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2011-09-02
*/
/***********************************************/

#ifndef __GROOPSGUI__MAINWINDOW_
#define __GROOPSGUI__MAINWINDOW_

#include <memory>
#include <QList>
#include <QMainWindow>
#include <QSettings>

/***** TYPES ***********************************/

namespace Ui
{
  class MainWindow;
}

class QAction;
class QMenu;
class QUndoGroup;
class QUndoView;
class TabEnvironment;
class FindReplaceDock;
class Tree;
class SideBar;
class ProgramListWidget;

/***** CLASS ***********************************/

class MainWindow : public QMainWindow
{
  Q_OBJECT

  std::unique_ptr<Ui::MainWindow> ui;
  QSettings          settings;
  QMenu             *menuFileLastOpened = nullptr;
  QUndoGroup        *undoGroup          = nullptr;
  QUndoView         *undoView           = nullptr;
  TabEnvironment    *tabEnvironment     = nullptr;
  FindReplaceDock   *findReplaceDock    = nullptr;
  SideBar           *sideBar            = nullptr;
  ProgramListWidget *programListWidget  = nullptr;

  /** @brief Fills the menu 'Open Recent'. */
  void updateRecentFilesMenu(const QStringList &fileNames);

public:
  explicit MainWindow(QWidget *parent=nullptr);
 ~MainWindow() override;

  Tree *getCurrentTree() const;

public slots:
  bool fileNew();
  bool fileOpen(const QString &fileName=QString());
  bool fileReOpen();
  bool fileClose();
  void fileCloseOther();
  void fileExit();
  void fileLastOpened(QAction *whichAction);
  void editFindReplace();
  void settingsCommand();
  void settingsPath();
  void helpAbout();
  void fileChanged(const QString &caption, const QString &fileName, bool isClean);

protected:
  void closeEvent(QCloseEvent *event) override;
};

/***** CLASS ***********************************/

class ActionList
{
public:
  QAction *fileNewAction               = nullptr;
  QAction *fileOpenAction              = nullptr;
  QAction *fileReOpenAction            = nullptr;
  QAction *fileShowInManagerAction     = nullptr;
  QAction *fileSaveAction              = nullptr;
  QAction *fileSaveAsAction            = nullptr;
  QAction *fileRunAction               = nullptr;
  QAction *fileCloseAction             = nullptr;
  QAction *fileCloseOtherAction        = nullptr;
  QAction *editCutAction               = nullptr;
  QAction *editCopyAction              = nullptr;
  QAction *editPasteAction             = nullptr;
  QAction *editPasteOverwriteAction    = nullptr;
  QAction *editAddAction               = nullptr;
  QAction *editRemoveAction            = nullptr;
  QAction *editAddVariableAction       = nullptr;
  QAction *editSetLoopAction           = nullptr;
  QAction *editSetConditionAction      = nullptr;
  QAction *editEnabledAction           = nullptr;
  QAction *editEnableAllAction         = nullptr;
  QAction *editDisableAllAction        = nullptr;
  QAction *editRenameAction            = nullptr;
  QAction *editUpdateNameAction        = nullptr;
  QAction *editAddCommentAction        = nullptr;
  QAction *editCollapseAllAction       = nullptr;
  QAction *editOpenExternallyAction    = nullptr;
  QAction *editShowInManagerAction     = nullptr;
  QAction *settingsPathAction          = nullptr;
  QAction *helpShowDescriptionsAction  = nullptr;
  QAction *helpShowResultsAction       = nullptr;
  QAction *helpOpenDocumentationAction = nullptr;
};

/***********************************************/

#endif
