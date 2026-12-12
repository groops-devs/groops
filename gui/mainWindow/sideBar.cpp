/***********************************************/
/**
* @file sideBar.cpp
*
* @brief Side bar and all of its components.
*
* @author Sebastian Strasser
* @date 2017-06-17
*/
/***********************************************/

#include "sideBar.h"
#include "tree/tree.h"
#include <QCollator>
#include <QContextMenuEvent>
#include <QHash>
#include <QHeaderView>
#include <QMenu>
#include <QMimeData>
#include <QMouseEvent>
#include <QScopedValueRollback>
#include <QStyleOption>
#include <QStylePainter>
#include <QUrl>

/***********************************************/

SideBar::SideBar(QWidget *parent) : QWidget(parent)
{
  try
  {
    layout = new QVBoxLayout(this);
    layout->setAlignment(Qt::AlignTop);
    layout->setSpacing(0);
    layout->setContentsMargins(0,0,0,0);

    _stackedWidget = new QStackedWidget(this);
    _stackedWidget->setHidden(settings.value("sideBar/isHidden", false).toBool());
    _lastWidth = settings.value("sideBar/width", parentWidget()->width()/5).toInt();

    buttonGroup.setExclusive(false);
    connect(&buttonGroup, &QButtonGroup::idClicked, this, &SideBar::buttonClicked);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void SideBar::saveSettings()
{
  settings.setValue("sideBar/width",        lastWidth());
  settings.setValue("sideBar/isHidden",     stackedWidget()->isHidden());
  settings.setValue("sideBar/currentIndex", stackedWidget()->currentIndex());
}

/***********************************************/

void SideBar::addSideBarWidget(const QString &buttonLabel, QWidget *widget)
{
  // add push button
  PushButtonVertical *button = new PushButtonVertical(buttonLabel, this);
  button->setMaximumWidth(button->sizeHint().width()); // width of the vertical button
  button->setFlat(true);
  button->setCheckable(true);
  button->setChecked(false);
  const int id = _stackedWidget->count();
  buttonGroup.addButton(button, id);
  layout->addWidget(button);

  _stackedWidget->addWidget(widget);

  // select the first widget or the one selected in the last session
  if((id == 0) || (id == settings.value("sideBar/currentIndex", 0).toInt()))
  {
    for(QAbstractButton *b : buttonGroup.buttons())
      b->setChecked(false);
    button->setChecked(!_stackedWidget->isHidden());
    _stackedWidget->setCurrentIndex(id);
  }
}

/***********************************************/

void SideBar::buttonClicked(int id)
{
  // deselect all others
  for(int i=0; i<_stackedWidget->count(); i++)
    if(i != id)
      buttonGroup.button(i)->setChecked(false);

  _stackedWidget->setVisible(buttonGroup.button(id)->isChecked());
  if(buttonGroup.button(id)->isChecked())
    _stackedWidget->setCurrentIndex(id);
}

/***********************************************/

void SideBar::widthChanged(int width, int /*index*/)
{
  if(!_stackedWidget->isHidden())
    _lastWidth = width;
}

/***********************************************/

void PushButtonVertical::paintEvent(QPaintEvent */*event*/)
{
  QStyleOptionButton option;
  initStyleOption(&option); // focus, hover, flat, checked, ... like a normal button
  const QString text = option.text;
  option.text.clear();

  QStylePainter painter(this);
  painter.drawControl(QStyle::CE_PushButton, option); // button without text

  // text from bottom to top
  painter.rotate(-90);
  style()->drawItemText(&painter, QRect(-height(), 0, height(), width()), Qt::AlignCenter | Qt::TextShowMnemonic, option.palette, isEnabled(), text, QPalette::ButtonText);
}

/***********************************************/

OpenFilesTreeWidget::OpenFilesTreeWidget(TabEnvironment *tabEnvironment, const ActionList &actionList) : actionList(actionList), tabEnvironment(tabEnvironment)
{
  setColumnCount(1);
  setHeaderHidden(true);
  setSortingEnabled(true);
  sortByColumn(0, Qt::AscendingOrder);
  viewport()->setAcceptDrops(true); // files from other programs
  populateTree();

  connect(tabEnvironment, &TabEnvironment::fileChanged,      this, &OpenFilesTreeWidget::fileChanged);
  connect(this,           &QTreeWidget::currentItemChanged,  this, &OpenFilesTreeWidget::onCurrentItemChanged);
}

/***********************************************/

void OpenFilesTreeWidget::populateTree()
{
  // remember collapsed status of folders
  QStringList collapsedFolders;
  for(auto it = QTreeWidgetItemIterator(this); *it; it++)
    if(((*it)->data(0, Qt::UserRole).toString() == "folder") && !(*it)->isExpanded())
      collapsedFolders.push_back((*it)->toolTip(0));

  clear(); // clear tree

  auto newFolderItem = [](const QString &name, const QString &path)
  {
    TreeWidgetItem *item = new TreeWidgetItem;
    item->setText(0, name);
    item->setToolTip(0, path);
    item->setData(0, Qt::UserRole, QVariant(QString("folder")));
    item->setIcon(0, QIcon(":/icons/scalable/folder.svg"));
    item->setFlags(Qt::ItemIsEnabled);
    return item;
  };

  // populate tree with opened files
  QHash<QString, QTreeWidgetItem*> rootItems; // root folders (drives) as top level items
  for(auto &tree : tabEnvironment->trees())
    if(!tree->fileName().isEmpty())
    {
      QStringList splitFileName = tree->fileName().split("/");

      // add root folder as top level item if treeWidget doesn't already have it
      QTreeWidgetItem *parentItem = rootItems.value(splitFileName[0], nullptr);
      if(!parentItem)
      {
        parentItem = newFolderItem(splitFileName[0].isEmpty() ? "/" : splitFileName[0], splitFileName[0]+"/");
        addTopLevelItem(parentItem);
        rootItems.insert(splitFileName[0], parentItem);
      }

      // iterate through non-root directories (file name comes after)
      for(int i=1; i<splitFileName.size()-1; i++)
      {
        // iterate through children of parentItem to see if this directory exists
        bool thisDirectoryExists = false;
        for(int k=0; k<parentItem->childCount(); k++)
          if(splitFileName[i] == parentItem->child(k)->text(0))
          {
            thisDirectoryExists = true;
            parentItem = parentItem->child(k);
            break;
          }

        if(!thisDirectoryExists)
        {
          QTreeWidgetItem *folderItem = newFolderItem(splitFileName[i], splitFileName.mid(0, i+1).join("/"));
          parentItem->addChild(folderItem);
          parentItem = folderItem;
        }
      }

      QTreeWidgetItem *childItem = new TreeWidgetItem(parentItem);
      childItem->setText(0,    tree->caption());
      childItem->setToolTip(0, tree->fileName());
      childItem->setData(0, Qt::UserRole, QVariant(QString("file")));
      childItem->setIcon(0, tree->isClean() ? QIcon(":/icons/scalable/text-xml.svg") : QIcon(":/icons/scalable/document-save.svg"));
    }

  // reduce branches to a maximum of one folder above the first file (root folders are kept)
  auto it = QTreeWidgetItemIterator(this);
  while(*it)
  {
    if((*it)->parent() && ((*it)->data(0, Qt::UserRole).toString() == "folder") && ((*it)->childCount() == 1) &&
       ((*it)->child(0)->data(0, Qt::UserRole).toString() == "folder"))
    {
      QTreeWidgetItem *child = (*it)->takeChild(0);
      (*it)->parent()->addChild(child);
      it = QTreeWidgetItemIterator(this);
    }
    else
      ++it;
  }

  // delete branches that don't contain any files
  it = QTreeWidgetItemIterator(this);
  while(*it)
  {
    if((*it)->data(0, Qt::UserRole).toString() == "folder" && !hasFileChild((*it)))
    {
      delete (*it);
      it = QTreeWidgetItemIterator(this);
    }
    else
      ++it;
  }

  // if only one top level item is left and it has no files as direct children, remove it and make children top level items
  while(topLevelItemCount() == 1)
  {
    QTreeWidgetItem *rootItem = this->topLevelItem(0);
    int directFileChildren = 0;
    for(int i=0; i<rootItem->childCount(); i++)
      if(rootItem->child(i)->data(0, Qt::UserRole).toString() == "file")
        directFileChildren++;
    if(directFileChildren > 0)
      break;
    this->insertTopLevelItems(topLevelItemCount(), rootItem->takeChildren());
    delete rootItem;
  }

  // restore expanded/collapsed status of folders
  expandAll();
  for(auto it=QTreeWidgetItemIterator(this); *it; it++)
    if(((*it)->data(0, Qt::UserRole).toString() == "folder") && collapsedFolders.contains((*it)->toolTip(0)))
      (*it)->setExpanded(false);

  // add newly created files (without associated XML file) to top level
  for(auto &tree : tabEnvironment->trees())
    if(tree->fileName().isEmpty())
    {
      QTreeWidgetItem *item = new TreeWidgetItem();
      item->setText(0, tree->caption());
      item->setData(0, Qt::UserRole, QVariant(QString("file")));
      item->setIcon(0, tree->isClean() ? QIcon(":/icons/scalable/text-xml.svg") : QIcon(":/icons/scalable/document-save.svg"));
      insertTopLevelItem(topLevelItemCount(), item);
    }
}

/***********************************************/

bool OpenFilesTreeWidget::hasFileChild(const QTreeWidgetItem *item) const
{
  for(int i=0; i<item->childCount(); i++)
    if((item->child(i)->data(0, Qt::UserRole).toString() == "file") || hasFileChild(item->child(i)))
      return true;
  return false;
}

/***********************************************/

void OpenFilesTreeWidget::onCurrentItemChanged(QTreeWidgetItem *current, QTreeWidgetItem */*previous*/)
{
  if(!current)
    return;
  for(auto &tree : tabEnvironment->trees())
    if((tree != tabEnvironment->currentTree()) && (current->text(0) == tree->caption()) && (current->toolTip(0) == tree->fileName()))
    {
      const QScopedValueRollback<bool> guard(isChangingTab, true); // tree is already shown correctly
      tabEnvironment->setCurrentTree(tree);
      break;
    }
}

/***********************************************/

void OpenFilesTreeWidget::fileChanged(const QString &caption, const QString &fileName, bool /*isClean*/)
{
  if(isChangingTab)
    return;
  const QSignalBlocker blocker(this);
  populateTree();
  for(auto it=QTreeWidgetItemIterator(this); *it; it++)
    if(((*it)->text(0) == caption) && ((*it)->toolTip(0) == fileName))
      this->setCurrentItem(*it);
}

/***********************************************/

void OpenFilesTreeWidget::mousePressEvent(QMouseEvent *event)
{
  QTreeWidgetItem *item = itemAt(event->pos());
  if(item && (event->button() == Qt::LeftButton) && (item->data(0, Qt::UserRole).toString() == "folder"))
    item->setExpanded(!item->isExpanded());
  else
    QTreeWidget::mousePressEvent(event);
}

/***********************************************/

void OpenFilesTreeWidget::contextMenuEvent(QContextMenuEvent *e)
{
  QTreeWidgetItem *item = itemAt(e->pos());
  if(!item || item->data(0, Qt::UserRole).toString() == "folder")
    return;
  setCurrentItem(item);

  QMenu contextMenu(this);
  contextMenu.addAction(actionList.fileNewAction);
  contextMenu.addAction(actionList.fileOpenAction);
  contextMenu.addAction(actionList.fileReOpenAction);
  contextMenu.addAction(actionList.fileShowInManagerAction);
  contextMenu.addSeparator();
  contextMenu.addAction(actionList.fileSaveAction);
  contextMenu.addAction(actionList.fileSaveAsAction);
  contextMenu.addSeparator();
  contextMenu.addAction(actionList.fileRunAction);
  contextMenu.addSeparator();
  contextMenu.addAction(actionList.fileCloseAction);
  contextMenu.addAction(actionList.fileCloseOtherAction);
  contextMenu.exec(e->globalPos());
}

/***********************************************/

void OpenFilesTreeWidget::dragEnterEvent(QDragEnterEvent *event)
{
  if(TreeWidget::acceptedLocalFiles(event).empty()) // file names?
    event->ignore();
}

/***********************************************/

void OpenFilesTreeWidget::dragMoveEvent(QDragMoveEvent *event)
{
  if(TreeWidget::acceptedLocalFiles(event).empty()) // file names?
    event->ignore();
}

/***********************************************/

void OpenFilesTreeWidget::dropEvent(QDropEvent *event)
{
  for(auto &fileName : TreeWidget::acceptedLocalFiles(event))
    tabEnvironment->fileOpen(fileName);
}

/***********************************************/

bool TreeWidgetItem::operator<(const QTreeWidgetItem &other) const
{
  if((this->data(0, Qt::UserRole).toString() == "file") && (other.data(0, Qt::UserRole).toString() == "folder"))
    return false;
  else if((this->data(0, Qt::UserRole).toString() == "folder") && (other.data(0, Qt::UserRole).toString() == "file"))
    return true;

  // natural order: case insensitive, numbers by value ("file2" before "file10")
  static const QCollator collator = []()
  {
    QCollator collator;
    collator.setNumericMode(true);
    collator.setCaseSensitivity(Qt::CaseInsensitive);
    return collator;
  }();
  return collator.compare(text(0), other.text(0)) < 0;
}

/***********************************************/
