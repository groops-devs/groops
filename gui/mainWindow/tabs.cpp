/***********************************************/
/**
* @file tabs.cpp
*
* @brief Tab environment.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2011-07-16
*/
/***********************************************/

#include <QApplication>
#include <QContextMenuEvent>
#include <QDir>
#include <QDrag>
#include <QFileDialog>
#include <QFileInfo>
#include <QMenu>
#include <QMessageBox>
#include <QMimeData>
#include <QProcess>
#include <QPushButton>
#include <QScopedValueRollback>
#include <QUndoGroup>
#include <QUrl>
#include "base/importGroops.h"
#include "tree/tree.h"
#include "mainWindow/mainWindow.h"
#include "tabs.h"

/***********************************************/

TabEnvironment::TabEnvironment(QWidget *parent, const ActionList &actionList_, QUndoGroup *undoGroup)
  : QTabWidget(parent), actionList(actionList_), undoGroup(undoGroup)
{
  try
  {
    TabBar *newTabBar = new TabBar(this);
    setTabBar(newTabBar);
    setMovable(true);
    setTabsClosable(true);
    setDocumentMode(true);

    relativeColumnWidth[0] = settings.value("tree/relativeColumnWidth0", 0.2).toDouble();
    relativeColumnWidth[1] = settings.value("tree/relativeColumnWidth1", 0.4).toDouble();
    relativeColumnWidth[2] = settings.value("tree/relativeColumnWidth2", 0.2).toDouble();

    QPushButton *addButton = new QPushButton(QIcon(":/icons/scalable/document-new.svg"), "");
    addButton->setFlat(true);
    addButton->resize(newTabBar->contentsRect().height(), newTabBar->contentsRect().height());
    addButton->setIconSize(addButton->contentsRect().size()*0.9);
    setCornerWidget(addButton, Qt::TopRightCorner);

    connect(addButton, &QPushButton::clicked,          this, &TabEnvironment::fileNew);
    connect(this,      &QTabWidget::currentChanged,    this, &TabEnvironment::tabChanged);
    connect(this,      &QTabWidget::tabCloseRequested, this, &TabEnvironment::tabClose);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TabEnvironment::saveSettings()
{
  settings.setValue("tree/relativeColumnWidth0", relativeColumnWidth[0]);
  settings.setValue("tree/relativeColumnWidth1", relativeColumnWidth[1]);
  settings.setValue("tree/relativeColumnWidth2", relativeColumnWidth[2]);
}

/***********************************************/
/***********************************************/

Tree *TabEnvironment::currentTree() const
{
  return qobject_cast<Tree*>(currentWidget());
}

/***********************************************/

void TabEnvironment::setCurrentTree(Tree *tree)
{
  setCurrentWidget(tree);
}

/***********************************************/

QList<Tree*> TabEnvironment::trees() const
{
  QList<Tree*> trees;
  for(int i=0; i<count(); i++)
    trees.push_back(treeAt(i));
  return trees;
}

/***********************************************/

Tree *TabEnvironment::treeAt(int index) const
{
  return qobject_cast<Tree*>(widget(index));
}

/***********************************************/

void TabEnvironment::applyColumnWidths(Tree *tree)
{
  const QScopedValueRollback<bool> guard(isApplyingColumnWidths, true);
  for(int i=0; i<static_cast<int>(relativeColumnWidth.size()); i++)
    tree->setColumnWidth(i, static_cast<int>(std::round(relativeColumnWidth[i]*width())));
}

/***********************************************/
/***********************************************/

bool TabEnvironment::newTab(const QString &fileName)
{
  try
  {
    auto treeTmp = std::make_unique<Tree>(nullptr, actionList, this);
    if(fileName.isEmpty() && !treeTmp->fileNew(QString("new%1").arg(++newFileCounter)))
      return false;
    if(!fileName.isEmpty() && !treeTmp->fileOpen(fileName))
      return false;
    Tree *tree = treeTmp.release(); // owned by the tab widget from now on

    applyColumnWidths(tree);
    undoGroup->addStack(tree->undoStack);
    connect(tree, &Tree::fileChanged,    this, &TabEnvironment::treeFileChanged);
    connect(tree, &Tree::sectionResized, this, &TabEnvironment::treeSectionResized);
    setCurrentIndex(insertTab(currentIndex()+1, tree, tree->caption()));
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool TabEnvironment::fileOpen(const QString &fileName)
{
  try
  {
    // no file name -> open file selector
    if(fileName.isEmpty())
    {
      QString defaultName;
      if(currentTree())
        defaultName = QFileInfo(currentTree()->fileName()).absolutePath();
      if(defaultName.isEmpty())
        defaultName = settings.value("files/workingDirectory", QDir::homePath()).toString();
      const QStringList fileNames = QFileDialog::getOpenFileNames(this, tr("Open File - GROOPS"), defaultName, tr("XML files (*.xml)"));
      bool ok = !fileNames.isEmpty();
      for(const QString &name : fileNames)
        ok = fileOpen(name) && ok; // an error does not stop opening the other files
      return ok;
    }

    // file is already opened? -> select tab
    for(int i=0; i<count(); i++)
      if(Tree::isSameFile(treeAt(i)->fileName(), fileName))
      {
        setCurrentIndex(i);
        return true;
      }

    // current tab is new and unchanged -> overwrite
    if(currentTree() && currentTree()->fileName().isEmpty() && currentTree()->isClean())
      return currentTree()->fileOpen(fileName);

    // new tab
    return newTab(fileName);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool TabEnvironment::fileOpenReplaceInTab(const QString &fileName)
{
  try
  {
    // file is already opened in another tab? -> select tab
    for(int i=0; i<count(); i++)
      if((i != currentIndex()) && Tree::isSameFile(treeAt(i)->fileName(), fileName))
      {
        setCurrentIndex(i);
        return true;
      }

    return currentTree() ? currentTree()->fileOpen(fileName) : newTab(fileName);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool TabEnvironment::fileReOpen()
{
  return currentTree() ? currentTree()->fileOpen(currentTree()->fileName()) : false;
}

/***********************************************/

bool TabEnvironment::fileClose()
{
  try
  {
    Tree *tree = currentTree();
    if(!tree || !tree->okToAbandon())
      return false;
    int index = currentIndex();
    if(count()==1)
      fileNew();
    removeTab(index);
    undoGroup->removeStack(tree->undoStack);
    tree->deleteLater();
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TabEnvironment::fileCloseOther()
{
  try
  {
    Tree *remainingTree = currentTree();
    if(!remainingTree)
      return;
    for(int i=count(); i-->0;)
      if(treeAt(i) != remainingTree)
      {
        setCurrentIndex(i);
        fileClose();
      }
    setCurrentTree(remainingTree);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool TabEnvironment::okToAbandon()
{
  QStringList fileList;
  for(int i=0; i<count(); i++)
  {
    if(!treeAt(i)->isClean())
      setCurrentIndex(i); // show the file the user is asked about
    if(!treeAt(i)->okToAbandon())
      return false;
    if(!treeAt(i)->fileName().isEmpty()) // after okToAbandon: a new file may have got a name
      fileList<<treeAt(i)->fileName();
  }

  if(count()) // no tab at all (e.g. closed during startup): keep the files of the last session
    settings.setValue("openFiles", fileList);
  return true;
}

/***********************************************/
/***********************************************/

void TabEnvironment::showEvent(QShowEvent *event)
{
  if(!isFullyLoaded)
  {
    isFullyLoaded = true;
    for(Tree *tree : trees())
      applyColumnWidths(tree);
  }
  QTabWidget::showEvent(event);
}

/***********************************************/

void TabEnvironment::resizeEvent(QResizeEvent *event)
{
  QTabWidget::resizeEvent(event);
  if(isFullyLoaded)
    for(Tree *tree : trees())
      applyColumnWidths(tree);
}

/***********************************************/
/***********************************************/

void TabEnvironment::treeSectionResized(int logicalIndex, int /*oldSize*/, int newSize)
{
  if((logicalIndex >= static_cast<int>(relativeColumnWidth.size())) || isApplyingColumnWidths || (width() <= 0))
    return;
  relativeColumnWidth[logicalIndex] = static_cast<double>(newSize)/width();
  for(Tree *tree : trees())
  {
    const QSignalBlocker blocker(tree);
    tree->setColumnWidth(logicalIndex, newSize);
  }
}

/***********************************************/

void TabEnvironment::treeFileChanged(const QString &/*caption*/, const QString &/*fileName*/, bool /*isClean*/)
{
  for(int i=0; i<count(); i++)
  {
    setTabToolTip(i, treeAt(i)->fileName());
    setTabText   (i, treeAt(i)->caption());
    setTabIcon   (i, treeAt(i)->isClean() ? QIcon() : QIcon(":/icons/scalable/document-save.svg"));
  }

  if(currentTree())
    emit fileChanged(currentTree()->caption(), currentTree()->fileName(), currentTree()->isClean());
}

/***********************************************/

void TabEnvironment::tabClose(int index)
{
  Tree *previousTree = currentTree();
  Tree *tree = treeAt(index);
  setCurrentIndex(index);
  fileClose();
  if(previousTree && (previousTree != tree)) // keep the tab that was active before
    setCurrentTree(previousTree);
}

/***********************************************/

void TabEnvironment::tabChanged(int index)
{
  if(tabBar()->currentIndex() != index)
    tabBar()->setCurrentIndex(index);

  // deselect all other tabs
  for(int i=0; i<count(); i++)
    if(i != index)
      treeAt(i)->setCurrent(false);

  if(currentTree())
  {
    currentTree()->setCurrent(true);
    undoGroup->setActiveStack(currentTree()->undoStack);
    emit fileChanged(currentTree()->caption(), currentTree()->fileName(), currentTree()->isClean());
  }
}

/***********************************************/
/***********************************************/

TabBar::TabBar(TabEnvironment *tabEnvironment) : QTabBar(tabEnvironment), tabEnvironment(tabEnvironment)
{
  setAcceptDrops(true);
}

/***********************************************/

void TabBar::mouseDoubleClickEvent(QMouseEvent */*e*/)
{
  tabEnvironment->fileNew();
}

/***********************************************/

void TabBar::contextMenuEvent(QContextMenuEvent *e)
{
  int index = tabAt(e->pos());
  if(index < 0)
    return;
  tabEnvironment->setCurrentIndex(index);
  Tree *tree = tabEnvironment->treeAt(index);

  QMenu contextMenu(this);
  contextMenu.addAction(tabEnvironment->actionList.fileNewAction);
  contextMenu.addAction(tabEnvironment->actionList.fileOpenAction);
  contextMenu.addAction(tabEnvironment->actionList.fileReOpenAction);
  contextMenu.addAction(tabEnvironment->actionList.fileShowInManagerAction);
  QAction *openInNewWindowAction = contextMenu.addAction(tr("Open in New Window"));
  openInNewWindowAction->setEnabled(tree && !tree->fileName().isEmpty() && tree->isClean());
  contextMenu.addSeparator();
  contextMenu.addAction(tabEnvironment->actionList.fileSaveAction);
  contextMenu.addAction(tabEnvironment->actionList.fileSaveAsAction);
  contextMenu.addSeparator();
  contextMenu.addAction(tabEnvironment->actionList.fileRunAction);
  contextMenu.addSeparator();
  contextMenu.addAction(tabEnvironment->actionList.editEnableAllAction);
  contextMenu.addAction(tabEnvironment->actionList.editDisableAllAction);
  contextMenu.addAction(tabEnvironment->actionList.editCollapseAllAction);
  contextMenu.addSeparator();
  contextMenu.addAction(tabEnvironment->actionList.fileCloseAction);
  contextMenu.addAction(tabEnvironment->actionList.fileCloseOtherAction);
  if(contextMenu.exec(e->globalPos()) == openInNewWindowAction)
    openInNewWindow(index);
}

/***********************************************/

bool TabBar::openInNewWindow(int index)
{
  Tree *tree = tabEnvironment->treeAt(index);
  if(!tree || tree->fileName().isEmpty())
    return false;
  if(!QProcess::startDetached(QCoreApplication::applicationFilePath(), {"-c", "-f", tree->fileName()}))
  {
    QMessageBox::warning(this, tr("Open in New Window - GROOPS"), tr("Cannot start '%1'.").arg(QCoreApplication::applicationFilePath()));
    return false;
  }
  return true;
}

/***********************************************/

void TabBar::dragEnterEvent(QDragEnterEvent *event)
{
  if((event->source() == this) || TreeWidget::acceptedLocalFiles(event).empty()) // own tabs are not dropped onto the tab bar
    QTabBar::dragEnterEvent(event);
}

/***********************************************/

void TabBar::dragMoveEvent(QDragMoveEvent *event)
{
  if((event->source() == this) || TreeWidget::acceptedLocalFiles(event).empty())
    event->ignore();
}

/***********************************************/

void TabBar::dropEvent(QDropEvent *event)
{
  const QStringList fileNames = TreeWidget::acceptedLocalFiles(event);
  if(!fileNames.isEmpty())
  {
    for(auto &fileName : fileNames)
      tabEnvironment->fileOpen(fileName);
  }
  else
    QTabBar::dropEvent(event);
}

/***********************************************/

void TabBar::mousePressEvent(QMouseEvent *event)
{
  if(event->button() == Qt::LeftButton)
    dragStartPosition = event->pos();
  QTabBar::mousePressEvent(event);
}

/***********************************************/

void TabBar::mouseMoveEvent(QMouseEvent *event)
{
  if(!(event->buttons() & Qt::LeftButton))
  {
    QTabBar::mouseMoveEvent(event);
    return;
  }

  // if cursor is within TabBar, call original event handler
  if(rect().contains(event->pos()))
  {
    QTabBar::mouseMoveEvent(event);
    return;
  }

  if((event->pos() - dragStartPosition).manhattanLength() < QApplication::startDragDistance())
    return;

  int index = tabAt(dragStartPosition);
  if(index < 0)
    return;

  // Tab is dragged outside of TabBar
  // --------------------------------
  tabEnvironment->setCurrentIndex(index);
  Tree *tree = tabEnvironment->currentTree();
  if(!tree || tree->fileName().isEmpty() || !tree->isClean()) // other windows and programs only see the saved file
    return;

  QDrag *drag = new QDrag(this);
  QMimeData *mimeData = new QMimeData;
  mimeData->setUrls({QUrl::fromLocalFile(tree->fileName())});
  drag->setMimeData(mimeData);

  // add small picture to mouse cursor
  const QPixmap pixmap = tree->grab();
  drag->setPixmap(pixmap.scaled(QSize(200, 200)*pixmap.devicePixelRatio(), Qt::KeepAspectRatio, Qt::SmoothTransformation));
  drag->setHotSpot(QPoint(-20,-20));

  Qt::DropAction dropAction = drag->exec(Qt::CopyAction); // never move, a file manager would move the file away

  bool isNewWindow = false;
  if((dropAction != Qt::IgnoreAction) && qobject_cast<QWidget*>(drag->target())) // dropped within this program -> open in new window
    isNewWindow = openInNewWindow(index);

  // the drag has taken the mouse button release: the tab bar ends moving the tab only with a release (also after a canceled drag)
  QMouseEvent click(QEvent::MouseButtonRelease, QPointF(dragStartPosition), QPointF(mapToGlobal(dragStartPosition)), Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
  QApplication::sendEvent(this, &click);

  // close tab if file is moved to the new window (Shift+Drag)
  if(isNewWindow && (QApplication::keyboardModifiers() == Qt::ShiftModifier))
    tabEnvironment->fileClose();
}

/***********************************************/
