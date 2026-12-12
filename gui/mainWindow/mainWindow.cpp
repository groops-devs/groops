/***********************************************/
/**
* @file mainWindow.cpp
*
* @brief The main window.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2011-09-02
*
*/
/***********************************************/

#include "ui_mainWindow.h"
#include <QComboBox>
#include <QFileInfo>
#include <QHBoxLayout>
#include <QLineEdit>
#include <QMessageBox>
#include <QScreen>
#include <QShortcut>
#include <QSplitter>
#include <QUndoGroup>
#include <QUndoView>
#include "base/importGroops.h"
#include "tree/tree.h"
#include "findReplaceDock/findReplaceDock.h"
#include "programDialog/programDialog.h"
#include "settingsDialog/settingsCommandDialog.h"
#include "settingsDialog/settingsPathDialog.h"
#include "mainWindow/sideBar.h"
#include "mainWindow/tabs.h"
#include "mainWindow.h"

/***********************************************/

MainWindow::MainWindow(QWidget *parent) : QMainWindow(parent), ui(std::make_unique<Ui::MainWindow>())
{
  try
  {
    ui->setupUi(this);
    undoGroup = new QUndoGroup(this);

    // Undo/Redo actions
    // -----------------
    QAction *editUndoAction = undoGroup->createUndoAction(this, tr("&Undo"));
    editUndoAction->setShortcuts(QKeySequence::Undo);
    editUndoAction->setIcon(QIcon(":/icons/scalable/edit-undo.svg"));
    ui->menuEdit->insertAction(ui->editCutAction, editUndoAction);
    ui->mainToolBar->addSeparator();
    ui->mainToolBar->addAction(editUndoAction);

    QAction *editRedoAction = undoGroup->createRedoAction(this, tr("&Redo"));
    editRedoAction->setShortcuts(QKeySequence::Redo);
    editRedoAction->setIcon(QIcon(":/icons/scalable/edit-redo.svg"));
    ui->menuEdit->insertAction(ui->editCutAction, editRedoAction);
    ui->mainToolBar->addAction(editRedoAction);
    ui->menuEdit->insertSeparator(ui->editCutAction);

    // signal slot connections
    // -----------------------
    connect(ui->fileNewAction,         &QAction::triggered, this, &MainWindow::fileNew);
    connect(ui->fileOpenAction,        &QAction::triggered, this, [this]() {fileOpen();});
    connect(ui->fileReOpenAction,      &QAction::triggered, this, &MainWindow::fileReOpen);
    connect(ui->fileCloseAction,       &QAction::triggered, this, &MainWindow::fileClose);
    connect(ui->fileCloseOtherAction,  &QAction::triggered, this, &MainWindow::fileCloseOther);
    connect(ui->fileExitAction,        &QAction::triggered, this, &MainWindow::fileExit);
    connect(ui->editFindReplaceAction, &QAction::triggered, this, &MainWindow::editFindReplace);
    connect(ui->settingsCommandAction, &QAction::triggered, this, &MainWindow::settingsCommand);
    connect(ui->settingsPathAction,    &QAction::triggered, this, &MainWindow::settingsPath);
    connect(ui->helpAboutAction,       &QAction::triggered, this, &MainWindow::helpAbout);
    connect(ui->seetingsEnabledVariableCompleterAction, &QAction::triggered, this, [this](bool state){settings.setValue("misc/enabledVariableCompleter", state);});
    ui->seetingsEnabledVariableCompleterAction->setChecked(settings.value("misc/enabledVariableCompleter", true).toBool());

    // additional keyboard shortcuts
    // -----------------------------
    ui->editFindReplaceAction->setShortcuts({tr("Ctrl+F"), tr("Ctrl+H")});
    ui->editRemoveAction->setShortcuts({tr("Del"), tr("Ctrl+-")});

    // restore window
    // --------------
    if(settings.contains("mainWindow/geometry"))
      restoreGeometry(settings.value("mainWindow/geometry").toByteArray());
    else if(screen())
    {
      const QRect available = screen()->availableGeometry();
      resize(available.size()*2/3);
      move(available.center()-rect().center());
    }

    // fill 'Open Recent' menu
    // ------------------------------------
    menuFileLastOpened = new QMenu(this);
    connect(menuFileLastOpened, &QMenu::triggered, this, &MainWindow::fileLastOpened);
    ui->fileOpenRecentAction->setMenu(menuFileLastOpened);
    updateRecentFilesMenu(settings.value("recentFiles").toStringList());

    // ActionList
    // ----------
    ActionList actionList;
    actionList.fileNewAction               = ui->fileNewAction;
    actionList.fileOpenAction              = ui->fileOpenAction;
    actionList.fileReOpenAction            = ui->fileReOpenAction;
    actionList.fileShowInManagerAction     = ui->fileShowInManagerAction;
    actionList.fileCloseAction             = ui->fileCloseAction;
    actionList.fileCloseOtherAction        = ui->fileCloseOtherAction;
    actionList.fileSaveAction              = ui->fileSaveAction;
    actionList.fileSaveAsAction            = ui->fileSaveAsAction;
    actionList.fileRunAction               = ui->fileRunAction;
    actionList.editCutAction               = ui->editCutAction;
    actionList.editCopyAction              = ui->editCopyAction;
    actionList.editPasteAction             = ui->editPasteAction;
    actionList.editPasteOverwriteAction    = ui->editPasteOverwriteAction;
    actionList.editAddAction               = ui->editAddAction;
    actionList.editRemoveAction            = ui->editRemoveAction;
    actionList.editAddVariableAction       = ui->editAddVariableAction;
    actionList.editSetLoopAction           = ui->editSetLoopAction;
    actionList.editSetConditionAction      = ui->editSetConditionAction;
    actionList.editEnabledAction           = ui->editEnabledAction;
    actionList.editEnableAllAction         = ui->editEnableAllAction;
    actionList.editDisableAllAction        = ui->editDisableAllAction;
    actionList.editRenameAction            = ui->editRenameAction;
    actionList.editUpdateNameAction        = ui->editUpdateNameAction;
    actionList.editAddCommentAction        = ui->editAddCommentAction;
    actionList.editCollapseAllAction       = ui->editCollapseAllAction;
    actionList.editOpenExternallyAction    = ui->editOpenExternallyAction;
    actionList.editShowInManagerAction     = ui->editShowInManagerAction;
    actionList.settingsPathAction          = ui->settingsPathAction;
    actionList.helpShowDescriptionsAction  = ui->helpShowDescriptionsAction;
    actionList.helpShowResultsAction       = ui->helpShowResultsAction;
    actionList.helpOpenDocumentationAction = ui->helpOpenDocumentationAction;

    // TabEnvironment
    // --------------
    tabEnvironment = new TabEnvironment(this, actionList, undoGroup);
    connect(tabEnvironment, &TabEnvironment::fileChanged, this, &MainWindow::fileChanged);

    // Side bar and side bar widgets
    // -----------------------------
    // Open Files widget
    OpenFilesTreeWidget *openFilesTreeWidget = new OpenFilesTreeWidget(tabEnvironment, actionList);

    // Undo Stack widget
    undoView = new QUndoView(undoGroup);
    undoView->setAlternatingRowColors(true);

    // Program List widget
    programListWidget = new ProgramListWidget();
    connect(programListWidget, &ProgramListWidget::addProgram, this, [this](const QString &name) {if(getCurrentTree()) getCurrentTree()->addProgram(name);});

    // Add widgets to side bar
    sideBar = new SideBar(this);
    sideBar->addSideBarWidget("Open Files",   openFilesTreeWidget);
    sideBar->addSideBarWidget("Program List", programListWidget);
    sideBar->addSideBarWidget("Undo Stack",   undoView);

    // Basic layout
    // ------------
    // Horizontal splitter (side bar widgets | tab environment)
    QSplitter *splitter = new QSplitter;
    splitter->setOrientation(Qt::Horizontal);
    splitter->addWidget(sideBar->stackedWidget());
    splitter->addWidget(tabEnvironment);
    splitter->setChildrenCollapsible(false);
    splitter->setStretchFactor(0, 0);
    splitter->setStretchFactor(1, 1);
    splitter->setSizes({sideBar->lastWidth(), std::max(1, width()-sideBar->lastWidth())});
    connect(splitter, &QSplitter::splitterMoved, sideBar, &SideBar::widthChanged);

    // Set layout (side bar | splitter) as central widget
    QHBoxLayout *layout = new QHBoxLayout(ui->centralWidget);
    layout->addWidget(sideBar);
    layout->addWidget(splitter);
    layout->setAlignment(sideBar, Qt::AlignTop);
    layout->setContentsMargins(0,0,0,0);
    layout->setSpacing(0);
    tabEnvironment->setFocus();

    // Find/Replace Dock
    // -----------------
    findReplaceDock = new FindReplaceDock(this);
    findReplaceDock->setAllowedAreas(Qt::TopDockWidgetArea | Qt::BottomDockWidgetArea);
    addDockWidget(Qt::BottomDockWidgetArea, findReplaceDock);
    findReplaceDock->hide();
    findReplaceDock->addAction(ui->editFindNextAction);     // shortcuts also active in the floating dock
    findReplaceDock->addAction(ui->editFindPreviousAction);
    connect(ui->editFindNextAction,     &QAction::triggered, this, [this]() {if(!findReplaceDock->getFindText().isEmpty()) findReplaceDock->clickedNext();});
    connect(ui->editFindPreviousAction, &QAction::triggered, this, [this]() {if(!findReplaceDock->getFindText().isEmpty()) findReplaceDock->clickedPrevious();});
    new QShortcut(QKeySequence::Cancel, findReplaceDock, this, [this]() {findReplaceDock->hide(); if(getCurrentTree()) getCurrentTree()->setFocus();}, Qt::WidgetWithChildrenShortcut);

    // restore position of tool bar and dock (all of them must exist)
    restoreState(settings.value("mainWindow/state").toByteArray());
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

MainWindow::~MainWindow() = default;

/***********************************************/

Tree *MainWindow::getCurrentTree() const
{
  return tabEnvironment->currentTree();
}

/***********************************************/

bool MainWindow::fileNew()                            {return tabEnvironment->fileNew();}
bool MainWindow::fileOpen(const QString &fileName)    {return tabEnvironment->fileOpen(fileName);}
bool MainWindow::fileReOpen()                         {return tabEnvironment->fileReOpen();}
bool MainWindow::fileClose()                          {return tabEnvironment->fileClose();}
void MainWindow::fileCloseOther()                     {tabEnvironment->fileCloseOther();}
void MainWindow::fileExit()                           {close();}

/***********************************************/

void MainWindow::fileLastOpened(QAction *whichAction)
{
  const QString fileName = whichAction->data().toString();
  if(!QFileInfo::exists(fileName))
  {
    QMessageBox::warning(this, tr("Open Recent - GROOPS"), tr("File '%1' does not exist anymore.").arg(fileName));
    QStringList fileNames = settings.value("recentFiles").toStringList();
    fileNames.removeAll(fileName);
    settings.setValue("recentFiles", fileNames);
    updateRecentFilesMenu(fileNames);
    return;
  }
  tabEnvironment->fileOpen(fileName);
}

/***********************************************/

void MainWindow::editFindReplace()
{
  auto widget = QApplication::focusWidget();
  QLineEdit *lineEdit = qobject_cast<QLineEdit*>(widget);
  if(!lineEdit && qobject_cast<QComboBox*>(widget))
    lineEdit = qobject_cast<QComboBox*>(widget)->lineEdit();
  if(lineEdit && !lineEdit->selectedText().isEmpty())
    findReplaceDock->setFindText(lineEdit->selectedText());

  findReplaceDock->show();
  findReplaceDock->raise();
  findReplaceDock->setFocusOnFind();
}

/***********************************************/

void MainWindow::settingsCommand()
{
  SettingsCommandDialog dialog(this);
  dialog.exec();
}

/***********************************************/

void MainWindow::settingsPath()
{
  SettingsPathDialog dialog(this);
  dialog.exec();
}

/***********************************************/

void MainWindow::helpAbout()
{
  QMessageBox::about(this, tr("About GROOPS GUI"),
                     tr("<h2>GROOPS Graphical User Interface</h2>"
                        "<p>Gravity Recovery Object Oriented Programming System"
                        "<p>Torsten Mayer-G&uuml;rr"
                        "<br>Wolfgang Mayer-G&uuml;rr"
                        "<br>Sebastian Strasser"
                        "<p>GitHub repository: <a href=\"https://github.com/groops-devs/groops\">https://github.com/groops-devs/groops</a></p>"
                        "<p>This GUI application uses the <a href=\"https://www.qt.io\">Qt framework</a> and Google's <a href=\"https://github.com/google/material-design-icons\">Material design icons</a>.</p>"));
}

/***********************************************/
/***********************************************/

void MainWindow::fileChanged(const QString &caption, const QString &fileName, bool isClean)
{
  try
  {
    Tree *tree = tabEnvironment->currentTree();
    if(tree == nullptr)
      return;

    // adapt window title
    setWindowTitle(caption+" [*] - GROOPS");
    setWindowModified(!isClean);

    // update Program List widget with programs from current schema
    programListWidget->init(tree);

    // add recent file
    if(!fileName.isEmpty() && isClean)
    {
      const int maxRecentFiles = 10;
      QStringList fileNames = settings.value("recentFiles").toStringList();
      fileNames.removeAll(fileName);
      fileNames.prepend(fileName);
      while(fileNames.size() > maxRecentFiles)
        fileNames.removeLast();
      settings.setValue("recentFiles", fileNames);
      updateRecentFilesMenu(fileNames);
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void MainWindow::updateRecentFilesMenu(const QStringList &fileNames)
{
  menuFileLastOpened->clear();
  for(const QString &name : fileNames)
    menuFileLastOpened->addAction(QString(name).replace("&", "&&"))->setData(name); // '&' would be a keyboard shortcut
  ui->fileOpenRecentAction->setEnabled(!fileNames.isEmpty());
}

/***********************************************/

void MainWindow::closeEvent(QCloseEvent *event)
{
  try
  {
    if(!tabEnvironment || tabEnvironment->okToAbandon())
    {
      settings.setValue("mainWindow/geometry", saveGeometry());
      settings.setValue("mainWindow/state",    saveState());
      if(sideBar)
        sideBar->saveSettings();
      if(tabEnvironment)
        tabEnvironment->saveSettings();
      event->accept();
    }
    else
      event->ignore();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
