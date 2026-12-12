/***********************************************/
/**
* @file programDialog.cpp
*
* @brief Program List Widget and Dialog.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2015-05-15
*/
/***********************************************/

#include <QSettings>
#include <QTreeWidget>
#include <QTreeWidgetItem>
#include <QList>
#include <QLabel>
#include <QDragEnterEvent>
#include <QMimeData>
#include <QDrag>
#include <QDialogButtonBox>
#include "base/importGroops.h"
#include "tree/tree.h"
#include "tree/treeElementProgram.h"
#include "programDialog.h"
#include "ui_programDialog.h"

/***********************************************/

ProgramListWidget::ProgramListWidget(QWidget *parent) : QWidget(parent)
{
  try
  {
    treeWidget               = new TreeWidget(this);
    lineEdit                 = new QLineEdit(this);
    QLabel      *label       = new QLabel("Filter:", this);
    QGridLayout *gridLayout  = new QGridLayout(this);

    gridLayout->addWidget(treeWidget, 0, 0, 1, 2);
    gridLayout->addWidget(label,      1, 0);
    gridLayout->addWidget(lineEdit,   1, 1);
    gridLayout->setContentsMargins(0, 0, 0, gridLayout->spacing());

    // init table
    // ----------
    QStringList headerLabel;
    treeWidget->setHeaderLabels(headerLabel << "Program" << "Comment" << "Tags");
    treeWidget->hideColumn(2);
    treeWidget->setColumnWidth(0, settings.value("programListWidget/columnWidth", 200).toInt());
    treeWidget->setAlternatingRowColors(true);
    treeWidget->setRootIsDecorated(false);
    treeWidget->setItemsExpandable(false);
    treeWidget->setSelectionMode(QAbstractItemView::SingleSelection);
    treeWidget->setDragEnabled(true);
    treeWidget->setAcceptDrops(false);
    treeWidget->setDragDropMode(QAbstractItemView::DragOnly);

    connect(treeWidget, &TreeWidget::itemSelectionChanged, this, &ProgramListWidget::itemSelectionChanged);
    connect(treeWidget, &TreeWidget::itemActivated,        this, &ProgramListWidget::itemActivated);
    connect(lineEdit,   &QLineEdit::textEdited,            this, &ProgramListWidget::filterChanged);

    lineEdit->setFocus();

    lineEdit->installEventFilter(this);
    treeWidget->installEventFilter(this);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

ProgramListWidget::ProgramListWidget(Tree *tree, int indexSelected, QWidget *parent) : ProgramListWidget(parent)
{
  init(tree, indexSelected);
}

/***********************************************/

ProgramListWidget::~ProgramListWidget()
{
  settings.setValue("programListWidget/columnWidth", columnWidth());
}

/***********************************************/

void ProgramListWidget::init(Tree *tree, int indexSelected)
{
  try
  {
    this->tree = tree;

    // rebuild only if the schema has changed (other file or file changed on disk)
    auto programListNew = tree->schema().programList;
    if(programListNew != programList)
    {
      programList = programListNew;
      treeWidget->clear(); // clear list
      for(int i=0; i<programList.size(); i++)
      {
        const QStringList tags = programList.at(i)->tags.isEmpty() ? QStringList("Untagged") : programList.at(i)->tags; // old schema without tags
        QTreeWidgetItem *item = new QTreeWidgetItem();
        item->setFlags(Qt::ItemIsEnabled | Qt::ItemIsSelectable);
        item->setIcon(0, QIcon(":/icons/scalable/program.svg"));
        item->setText(0, programList.at(i)->names.front());
        item->setText(1, programList.at(i)->annotation);
        item->setText(2, tags.join(", "));
        item->setData(0, Qt::UserRole, i); // index in programList

        QList<QTreeWidgetItem*> tagItems = treeWidget->findItems(tags.front(), Qt::MatchExactly, 0);
        QTreeWidgetItem *tagItem;
        if(tagItems.size())
          tagItem = tagItems.at(0);
        else
        {
          tagItem = new QTreeWidgetItem();
          tagItem->setText(0, tags.front());
          treeWidget->addTopLevelItem(tagItem);
        }
        tagItem->addChild(item);
      }
    }

    // set indexSelected
    for(QTreeWidgetItemIterator item(treeWidget); *item; item++)
      if((*item)->data(0, Qt::UserRole).isValid() && ((*item)->data(0, Qt::UserRole).toInt() == indexSelected))
      {
        (*item)->setSelected(true);
        treeWidget->setCurrentItem(*item);
        break;
      }

    treeWidget->expandAll();
    filterChanged(lineEdit->text());
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ProgramListWidget::setColumnWidth(int width)
{
  treeWidget->setColumnWidth(0, width);
}

/***********************************************/

int ProgramListWidget::selectedIndex()
{
  return treeWidget->getItemIndex(treeWidget->currentItem());
}

/***********************************************/

bool ProgramListWidget::eventFilter(QObject *obj, QEvent *event)
{
  try
  {
    if(event->type() == QEvent::KeyPress)
    {
      QKeyEvent *keyEvent = static_cast<QKeyEvent*>(event);
      const bool isFilterKey = (!keyEvent->text().isEmpty() || keyEvent->key() == Qt::Key_Left   || keyEvent->key() == Qt::Key_Right
                                                            || keyEvent->key() == Qt::Key_Delete || keyEvent->key() == Qt::Key_Backspace);
      if(obj != treeWidget && !isFilterKey)
      {
        treeWidget->setFocus();
        return QApplication::sendEvent(treeWidget, keyEvent);
      }
      else if(obj != lineEdit && isFilterKey)
      {
        lineEdit->setFocus();
        return QApplication::sendEvent(lineEdit, keyEvent);
      }
    }

    return QWidget::eventFilter(obj, event);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ProgramListWidget::itemActivated(QTreeWidgetItem *item, int /*column*/)
{
  try
  {
    if(!item || item->childCount() || item->isHidden())
      return;
    emit programSelected(treeWidget->getItemIndex(item));
    emit addProgram(programList.at(treeWidget->getItemIndex(item))->names.front());
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ProgramListWidget::filterChanged(QString text)
{
  try
  {
    QStringList filterStrings = text.split(" ");
    if(!filterStrings.size())
      return;

    // find items containing the first filter string
    QList<QTreeWidgetItem*> itemsFound;
    itemsFound.append(treeWidget->findItems(filterStrings.at(0), Qt::MatchContains | Qt::MatchRecursive, 0));
    itemsFound.append(treeWidget->findItems(filterStrings.at(0), Qt::MatchContains | Qt::MatchRecursive, 1));
    itemsFound.append(treeWidget->findItems(filterStrings.at(0), Qt::MatchContains | Qt::MatchRecursive, 2));
    itemsFound = QSet<QTreeWidgetItem*>(itemsFound.begin(), itemsFound.end()).values();

    // remove items that don't contain further filter strings
    for(int i=1; i<filterStrings.size(); i++)
      for(int j=itemsFound.size(); j-->0;)
        if(!itemsFound.at(j)->text(0).contains(filterStrings.at(i), Qt::CaseInsensitive) && !itemsFound.at(j)->text(1).contains(filterStrings.at(i), Qt::CaseInsensitive))
          itemsFound.removeAt(j);

    // hide all items
    for(QTreeWidgetItemIterator it(treeWidget); *it; it++)
      (*it)->setHidden(true);

    // show found items
    for(int i=0; i<itemsFound.size(); i++)
    {
      itemsFound.at(i)->setHidden(false);
      if(itemsFound.at(i)->parent())
        itemsFound.at(i)->parent()->setHidden(false);
    }

    itemSelectionChanged();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ProgramListWidget::itemSelectionChanged()
{
  try
  {
    QTreeWidgetItem *item = treeWidget->currentItem();
    emit selectionChanged(item && !item->childCount() && !item->isHidden());
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

int ProgramListWidget::TreeWidget::getItemIndex(QTreeWidgetItem *item)
{
  try
  {
    if(!item || !item->data(0, Qt::UserRole).isValid()) // tag items have no index
      return -1;
    return item->data(0, Qt::UserRole).toInt();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ProgramListWidget::TreeWidget::mousePressEvent(QMouseEvent *event)
{
  try
  {
    if(event->button() == Qt::LeftButton)
      dragStartPosition = event->pos();
    QTreeWidget::mousePressEvent(event);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ProgramListWidget::TreeWidget::mouseMoveEvent(QMouseEvent *event)
{
  try
  {
    // use original event handler if it is not a movement with pressed left mouse button starting over a program
    const int index = getItemIndex(itemAt(dragStartPosition));
    if(!(event->buttons() & Qt::LeftButton) || ((event->pos()-dragStartPosition).manhattanLength() < QApplication::startDragDistance()) ||
       (index < 0) || (index >= programListWidget->programList.size()) || !programListWidget->tree)
    {
      QTreeWidget::mouseMoveEvent(event);
      return;
    }

    // create xml data from a temporary element with default values
    const std::unique_ptr<TreeElement> element(TreeElement::newTreeElement(programListWidget->tree, nullptr, programListWidget->programList.at(index), "",
                                                                           XmlNodePtr(nullptr), true/*fillWithDefaults*/, {}));
    XmlNodePtr xmlNode = XmlNode::create("program");
    writeAttribute(xmlNode, "xsdType", "programType");
    xmlNode->addChild(element->createXmlTree());

    // create mime data
    QString xmlData;
    QTextStream stream(&xmlData, QIODevice::WriteOnly);
    XmlNode::write(stream, xmlNode);
    stream.flush();
    QMimeData *mimeData = new QMimeData;
    mimeData->setData("application/x-groops", xmlData.toUtf8());

    // perform drag
    QDrag *drag = new QDrag(viewport());
    drag->setMimeData(mimeData);
    drag->exec(Qt::CopyAction);

    event->accept();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

ProgramDialog::ProgramDialog(TreeElementProgram *treeElement, QWidget *parent)
  : QDialog(parent), ui(std::make_unique<Ui::ProgramDialog>()), treeElement(treeElement)
{
  try
  {
    ui->setupUi(this);

    // restore size and position of window
    // -----------------------------------
    restoreGeometry(settings.value("programDialog/geometry").toByteArray());

    programListWidget = new ProgramListWidget(treeElement->tree, treeElement->selectedIndex(), this);
    programListWidget->setColumnWidth(settings.value("programDialog/columnWidth", 350).toInt());
    ui->verticalLayout->addWidget(programListWidget);

    QDialogButtonBox *buttonBox = new QDialogButtonBox(QDialogButtonBox::Ok|QDialogButtonBox::Cancel);
    ui->verticalLayout->addWidget(buttonBox);

    connect(programListWidget, &ProgramListWidget::selectionChanged, buttonBox->button(QDialogButtonBox::Ok), &QPushButton::setEnabled);
    connect(programListWidget, &ProgramListWidget::programSelected, this, &ProgramDialog::programSelected);
    connect(buttonBox, &QDialogButtonBox::accepted, this, &QDialog::accept);
    connect(buttonBox, &QDialogButtonBox::rejected, this, &QDialog::reject);

    buttonBox->button(QDialogButtonBox::Ok)->setEnabled(programListWidget->selectedIndex() >= 0);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

ProgramDialog::~ProgramDialog()
{
  settings.setValue("programDialog/geometry",    saveGeometry());
  settings.setValue("programDialog/columnWidth", programListWidget->columnWidth());
}

/***********************************************/

void ProgramDialog::programSelected(int index)
{
  treeElement->changeSelectedIndex(index);
  QDialog::accept();
}

/***********************************************/

void ProgramDialog::accept()
{
  int index = programListWidget->selectedIndex();
  if(index >= 0)
    programSelected(index);
}


/***********************************************/
