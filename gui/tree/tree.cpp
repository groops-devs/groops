/***********************************************/
/**
* @file tree.cpp
*
* @brief Editable tree from XML schema.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-07
*/
/***********************************************/

#include <QtDebug>
#include <QMimeData>
#include <QDrag>
#include <QSettings>
#include <QTreeWidget>
#include <QHeaderView>
#include <QClipboard>
#include <QProcess>
#include <QApplication>
#include <QMessageBox>
#include <QFileDialog>
#include <QInputDialog>
#include <QMenu>
#include <QComboBox>
#include <QAbstractSpinBox>
#include <QWheelEvent>
#include <QContextMenuEvent>
#include <QTextStream>
#include <QUrl>
#include <QDesktopServices>
#include <QVBoxLayout>
#include <QFrame>
#include <QLabel>
#include <QDateTime>
#include <QFile>
#include <QFileInfo>
#include <QHash>
#include "base/importGroops.h"
#include "base/xml.h"
#include "base/schema.h"
#include "tree/treeItem.h"
#include "tree/treeElement.h"
#include "tree/treeElementAdd.h"
#include "tree/treeElementComplex.h"
#include "tree/treeElementFileName.h"
#include "tree/treeElementGlobal.h"
#include "tree/treeElementProgram.h"
#include "tree/treeElementLoopCondition.h"
#include "tree/treeElementComment.h"
#include "tree/treeElementUnknown.h"
#include "addVariableDialog/addVariableDialog.h"
#include "executeDialog/executeDialog.h"
#include "settingsDialog/settingsPathDialog.h"
#include "settingsDialog/settingsCommandDialog.h"
#include "tree/tree.h"
#ifdef _WIN32
#undef  NOMINMAX
#define NOMINMAX 1
#include "windows.h"
#endif

/***********************************************/
/***********************************************/

Tree::Tree(QWidget *parent, const ActionList &actionList_, TabEnvironment *tabEnvironment) : QWidget(parent), actionList(actionList_)

{
  try
  {
    this->undoStack = new QUndoStack(this);

    // Layout
    // ======
    auto createBar = [this](const QIcon &icon, QLabel *label, const std::vector<QPushButton*> &buttons)
    {
      auto frame = new QFrame(this);
      frame->setFrameStyle(QFrame::Box);
      QLabel *iconLabel = new QLabel(this);
      iconLabel->setPixmap(icon.pixmap(24,24));
      QHBoxLayout *layoutBar = new QHBoxLayout(frame);
      layoutBar->addWidget(iconLabel);
      layoutBar->addWidget(label, 1);
      for(QPushButton *button : buttons)
        layoutBar->addWidget(button);
      layoutBar->setContentsMargins(3, 3, 3, 3);
      frame->setVisible(false);
      return frame;
    };

    // Bar handling external file changes
    // ----------------------------------
    {
      QPushButton *buttonReopen = new QPushButton(QIcon(":/icons/scalable/view-refresh.svg"), "Reopen", this);
      QPushButton *buttonIgnore = new QPushButton(QIcon(":/icons/scalable/ignore.svg"), "Ignore", this);
      barFileExternallyChanged = createBar(QIcon(":/icons/scalable/warning.svg"), new QLabel("File was modified externally. Reopen?", this), {buttonReopen, buttonIgnore});
      connect(buttonReopen, &QPushButton::clicked, this, &Tree::barFileExternallyChangedReopen);
      connect(buttonIgnore, &QPushButton::clicked, barFileExternallyChanged, &QFrame::hide);
    }

    // Bar handling broken links
    // -------------------------
    {
      QPushButton *buttonShowAll   = new QPushButton(QIcon(":/icons/scalable/edit-find-replace.svg"), "Show all", this);
      QPushButton *buttonIgnore    = new QPushButton(QIcon(":/icons/scalable/ignore.svg"), "Ignore", this);
      labelBrokenLinks = new QLabel(this);
      barBrokenLinks = createBar(QIcon(":/icons/scalable/warning.svg"), labelBrokenLinks, {buttonShowAll, buttonIgnore});
      connect(buttonShowAll, &QPushButton::clicked, this, &Tree::barBrokenLinksExpand);
      connect(buttonIgnore,  &QPushButton::clicked, barBrokenLinks, &QFrame::hide);
    }

    // Bar handling unknown elements
    // -----------------------------
    {
      QPushButton *buttonShowAll   = new QPushButton(QIcon(":/icons/scalable/edit-find-replace.svg"), "Show all", this);
      QPushButton *buttonRemoveAll = new QPushButton(QIcon(":/icons/scalable/edit-delete.svg"), "Remove all", this);
      QPushButton *buttonIgnore    = new QPushButton(QIcon(":/icons/scalable/ignore.svg"), "Ignore", this);
      buttonRemoveAll->setMinimumWidth(95);
      labelUnknownElements = new QLabel(this);
      barUnknownElements = createBar(QIcon(":/icons/scalable/help-about.svg"), labelUnknownElements, {buttonShowAll, buttonRemoveAll, buttonIgnore});
      connect(buttonShowAll,   &QPushButton::clicked, this, &Tree::barUnknownElementsExpand);
      connect(buttonRemoveAll, &QPushButton::clicked, this, &Tree::barUnknownElementsRemoveAll);
      connect(buttonIgnore,    &QPushButton::clicked, barUnknownElements, &QFrame::hide);
    }

    // Bar handling schema renamed elements
    // ------------------------------------
    {
      QPushButton *buttonShowAll   = new QPushButton(QIcon(":/icons/scalable/edit-find-replace.svg"), "Show all", this);
      QPushButton *buttonUpdateAll = new QPushButton(QIcon(":/icons/scalable/edit-rename.svg"), "Update all", this);
      QPushButton *buttonIgnore    = new QPushButton(QIcon(":/icons/scalable/ignore.svg"), "Ignore", this);
      buttonUpdateAll->setMinimumWidth(95);
      labelSchemaRenamedElements = new QLabel(this);
      barSchemaRenamedElements = createBar(QIcon(":/icons/scalable/help-about.svg"), labelSchemaRenamedElements, {buttonShowAll, buttonUpdateAll, buttonIgnore});
      connect(buttonShowAll,   &QPushButton::clicked, this, &Tree::barSchemaRenamedElementsExpand);
      connect(buttonUpdateAll, &QPushButton::clicked, this, &Tree::barSchemaRenamedElementsUpdateAll);
      connect(buttonIgnore,    &QPushButton::clicked, barSchemaRenamedElements, &QFrame::hide);
    }

    // Bar handling deprecated elements
    // --------------------------------
    {
      QPushButton *buttonShowAll   = new QPushButton(QIcon(":/icons/scalable/edit-find-replace.svg"), "Show all", this);
      QPushButton *buttonIgnore    = new QPushButton(QIcon(":/icons/scalable/ignore.svg"), "Ignore", this);
      labelDeprecatedElements = new QLabel(this);
      barDeprecatedElements = createBar(QIcon(":/icons/scalable/help-about.svg"), labelDeprecatedElements, {buttonShowAll, buttonIgnore});
      connect(buttonShowAll, &QPushButton::clicked, this, &Tree::barDeprecatedElementsExpand);
      connect(buttonIgnore,  &QPushButton::clicked, barDeprecatedElements, &QFrame::hide);
    }

    updateBarStyle();

    this->treeWidget = new TreeWidget(this, tabEnvironment);

    QVBoxLayout *layout = new QVBoxLayout();
    layout->setSpacing(3);
    layout->setContentsMargins(0, 3, 0, 0);
    layout->addWidget(barFileExternallyChanged);
    layout->addWidget(barBrokenLinks);
    layout->addWidget(barUnknownElements);
    layout->addWidget(barSchemaRenamedElements);
    layout->addWidget(barDeprecatedElements);
    layout->addWidget(treeWidget, 1);
    setLayout(layout);

    // QTreeWidget events
    // ------------------
    connect(QApplication::clipboard(), &QClipboard::dataChanged, this, &Tree::treeClipboardDataChanged);
    connect(treeWidget, &TreeWidget::customContextMenuRequested, this, &Tree::treeContextMenuRequested);
    connect(treeWidget, &TreeWidget::currentItemChanged,         this, &Tree::treeCurrentItemChanged);
    connect(treeWidget, &TreeWidget::itemSelectionChanged,       this, &Tree::treeItemSelectionChanged);
    connect(treeWidget, &TreeWidget::itemClicked,                this, &Tree::treeItemClicked);
    connect(treeWidget, &TreeWidget::itemDoubleClicked,          this, &Tree::treeItemDoubleClicked);
    connect(treeWidget->header(), &QHeaderView::sectionResized,  this, &Tree::sectionResized);

    // connection to actions
    // ---------------------
    connect(actionList.fileSaveAction,              &QAction::triggered, this, &Tree::fileSave);
    connect(actionList.fileSaveAsAction,            &QAction::triggered, this, &Tree::fileSaveAs);
    connect(actionList.fileRunAction,               &QAction::triggered, this, &Tree::fileRun);
    connect(actionList.fileShowInManagerAction,     &QAction::triggered, this, &Tree::fileShowInManager);
    connect(actionList.editCutAction,               &QAction::triggered, this, &Tree::editCut);
    connect(actionList.editCopyAction,              &QAction::triggered, this, &Tree::editCopy);
    connect(actionList.editPasteAction,             &QAction::triggered, this, &Tree::editPaste);
    connect(actionList.editPasteOverwriteAction,    &QAction::triggered, this, &Tree::editPasteOverwrite);
    connect(actionList.editAddAction,               &QAction::triggered, this, &Tree::editAdd);
    connect(actionList.editRemoveAction,            &QAction::triggered, this, &Tree::editRemove);
    connect(actionList.editAddVariableAction,       &QAction::triggered, this, &Tree::editAddVariable);
    connect(actionList.editSetLoopAction,           &QAction::triggered, this, &Tree::editSetLoop);
    connect(actionList.editSetConditionAction,      &QAction::triggered, this, &Tree::editSetCondition);
    connect(actionList.editEnabledAction,           &QAction::triggered, this, &Tree::editEnabled);
    connect(actionList.editEnableAllAction,         &QAction::triggered, this, &Tree::editEnableAll);
    connect(actionList.editDisableAllAction,        &QAction::triggered, this, &Tree::editDisableAll);
    connect(actionList.editRenameAction,            &QAction::triggered, this, &Tree::editRename);
    connect(actionList.editUpdateNameAction,        &QAction::triggered, this, &Tree::editUpdateName);
    connect(actionList.editAddCommentAction,        &QAction::triggered, this, &Tree::editAddComment);
    connect(actionList.editCollapseAllAction,       &QAction::triggered, this, &Tree::editCollapseAll);
    connect(actionList.editOpenExternallyAction,    &QAction::triggered, this, &Tree::editOpenExternally);
    connect(actionList.editShowInManagerAction,     &QAction::triggered, this, &Tree::editShowInManager);
    connect(actionList.helpShowDescriptionsAction,  &QAction::triggered, this, &Tree::helpShowDescriptions);
    connect(actionList.helpShowResultsAction,       &QAction::triggered, this, &Tree::helpShowResults);
    connect(actionList.helpOpenDocumentationAction, &QAction::triggered, this, &Tree::helpOpenDocumentation);

    actionList.helpShowDescriptionsAction->setChecked(settings.value("misc/showDescriptions", true).toBool());
    actionList.helpShowResultsAction->setChecked(settings.value("misc/showResults", true).toBool());
    helpShowDescriptions(actionList.helpShowDescriptionsAction->isChecked());
    helpShowResults(actionList.helpShowResultsAction->isChecked());

    // track state of file via undoStack
    connect(undoStack, &QUndoStack::cleanChanged, this, &Tree::undoStackCleanChanged);

    // check state of file on disk
    connect(&fileWatcher, &QFileSystemWatcher::fileChanged, this, [this]
    {
      // many editors save by writing a new file and renaming it, the watcher then loses the file
      fileWatcher.addPath(fileName());
      barFileExternallyChanged->setVisible(true);
    });
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

Tree::~Tree()
{
  const QSignalBlocker blocker1(this);
  const QSignalBlocker blocker2(undoStack);
  _isCurrent = false;
  undoStack->clear();
  setSelectedItem(nullptr);
  if(rootElement)
    rootElement->removeItem();
}

/***********************************************/

bool Tree::readSchema()
{
  try
  {
    // parsed schema files are shared by all trees (the schema is not changed by the GUI)
    struct CachedSchema {QDateTime lastModified; qint64 size=0; Schema schema;};
    static QHash<QString, CachedSchema> schemaCache;

    const QString fileName = settings.value("files/schemaFile").toString();
    _fileInfoSchema = QFileInfo(fileName);
    Schema schema;
    auto iter = schemaCache.constFind(_fileInfoSchema.absoluteFilePath());
    const bool isCached = (iter != schemaCache.constEnd()) && _fileInfoSchema.exists() &&
                          (iter->lastModified == _fileInfoSchema.lastModified()) &&
                          (iter->size == _fileInfoSchema.size());
    QString errorMessage;
    if(isCached)
      schema = iter->schema;
    else if(!schema.readFile(fileName, errorMessage))
    {
      if(errorMessage.isEmpty())
        errorMessage = tr("'global', 'loopType' or 'conditionType' not found");
      QMessageBox::critical(this , tr("GROOPS"), tr("File '%1' seems not to be a valid XSD schema:\n%2").arg(fileName, errorMessage));
      return false;
    }

    if(!isCached)
      schemaCache.insert(_fileInfoSchema.absoluteFilePath(), CachedSchema{_fileInfoSchema.lastModified(), _fileInfoSchema.size(), schema});
    _schema = schema;
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::createTree(const QString &fileName, const QDir &workingDirectory, XmlNodePtr xmlNode)
{
  const QSignalBlocker blocker1(this);
  const QSignalBlocker blocker2(undoStack);

  // store old state in case of errors
  auto rootElementOld      = this->rootElement;
  auto workingDirectoryOld = this->workingDirectory;
  auto _fileNameOld        = this->_fileName;

  try
  {
    // clear tree
    setSelectedItem(nullptr);
    if(rootElement)
      rootElement->removeItem();

    rootElement   = nullptr;
    _fileName     = fileName;
    this->workingDirectory = workingDirectory;
    TreeElement *element = TreeElement::newTreeElement(this, nullptr, schema().root, "", xmlNode, !xmlNode/*fillWithDefaults*/, {fileName});
    rootElement = dynamic_cast<TreeElementComplex*>(element); // set rootElement after complete initialization
    if(!rootElement)
    {
      delete element;
      throw(Exception("root element must be complex"));
    }
    rootElement->QObject::setParent(this);

    TreeElement::Variables variables;
    variables.setVariable("groopsConfigFile", "string_", stripWorkingDirectory(fileName));
    variables.setVariable("workingDir",       "string_", workingDirectory.path());
    rootElement->updateVariables(variables, {});
    rootElement->createItem(nullptr, nullptr, true)->setExpanded(true);
  }
  catch(std::exception &e)
  {
    // restore old state
    this->rootElement      = rootElementOld;
    this->workingDirectory = workingDirectoryOld;
    this->_fileName        = _fileNameOld;
    this->rootElement->createItem(nullptr, nullptr, true)->setExpanded(true);
    QMessageBox::critical(this , tr("GROOPS"), tr("File '%1' seems not to be a valid groops config file:\n%2").arg(fileName, e.what()));
    return;
  }

  _isClean = true;
  undoStack->clear();
  brokenLinkCount = unknownCount = renamedCount = deprecatedCount = 0;
  barFileExternallyChanged->setHidden(true);
  barBrokenLinks->setHidden(true);
  barUnknownElements->setHidden(true);
  barSchemaRenamedElements->setHidden(true);
  barDeprecatedElements->setHidden(true);
  treeChanged();
  delete rootElementOld;
}

/***********************************************/
/***********************************************/

void Tree::setCurrent(bool isCurrent)
{
  if(!isCurrent)
    setSelectedItem(nullptr);
  _isCurrent = isCurrent;
  if(isCurrent)
    updateActions(); // the actions are shared by all trees
}

/***********************************************/

void Tree::setSelectedItem(TreeItem *item)
{
  try
  {
    if(item == _selectedItem)
      return;

    // old item lost selection
    if(_selectedItem)
      _selectedItem->lostCurrent();

    // new item gets selection
    _selectedItem = item;
    if(_selectedItem)
      _selectedItem->becomeCurrent();
    updateActions();

    if(_selectedItem != treeWidget->currentItem())
      treeWidget->setCurrentItem(item);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

TreeElement *Tree::selectedElement() const
{
  return _selectedItem ? _selectedItem->treeElement() : nullptr;
}

/***********************************************/
/***********************************************/

bool Tree::isSameFile(const QString &fileName1, const QString &fileName2)
{
  if(fileName1.isEmpty() || fileName2.isEmpty())
    return false;
  const QFileInfo info1(fileName1), info2(fileName2);
  if(info1.exists() && info2.exists())
    return info1 == info2; // canonical paths, case insensitive on Windows
  return info1.absoluteFilePath() == info2.absoluteFilePath();
}

/***********************************************/

QString Tree::addWorkingDirectory(const QString &filename) const
{
  return QFileInfo(workingDirectory, filename).absoluteFilePath();
}

/***********************************************/

QString Tree::stripWorkingDirectory(const QString &filename) const
{
  try
  {
    if((workingDirectory == QDir()) || !workingDirectory.exists())
      return filename;
    QString filenameNew = workingDirectory.relativeFilePath(filename);
    return (filenameNew.size() < filename.size()) ? filenameNew : filename;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool Tree::okToAbandon()
{
  try
  {
    if(isClean())
      return true;

    auto button = QMessageBox::question(this , tr("Close File - GROOPS"), tr("File '%1' was changed.\nDo you want to save the file?").arg(caption()),
                                        QMessageBox::Save | QMessageBox::Discard | QMessageBox::Cancel, QMessageBox::Save);
    if(button == QMessageBox::Save)
      return fileSave();
    return (button == QMessageBox::Discard);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool Tree::fileNew(const QString &caption, bool askToSave)
{
  try
  {
    if(askToSave && !okToAbandon())
      return false;

    if(!readSchema())
      return false;

    {
      const QSignalBlocker blocker(this); // do not emit fileChanged before the new name is set
      // try to open template file, otherwise use the defaults of the schema
      const QString templateFile = settings.value("files/templateFile").toString();
      if(!QFileInfo(templateFile).isFile() || !fileOpen(templateFile, false))
        createTree(QString(), QDir(), nullptr);
    }

    _fileName.clear();
    workingDirectory = QDir();
    _caption = caption;
    if(fileWatcher.files().size()) fileWatcher.removePaths(fileWatcher.files()); // the template is not watched
    emit fileChanged(caption, fileName(), isClean());
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool Tree::fileOpen(QString fileName, bool askToSave)
{
  try
  {
    if(askToSave && !okToAbandon())
      return false;
    if(fileName.isEmpty())
      fileName = _fileName; // try to reopen
    if(fileName.isEmpty())
      return fileNew(caption(), false); // new file without name

    if(!readSchema())
      return false;

    // read xml file
    // -------------
    QFile file(fileName);
    if(!file.open(QFile::ReadOnly | QFile::Text))
    {
      QMessageBox::critical(this , tr("Open file - GROOPS"), tr("Cannot open file '%1'.").arg(fileName));
      return false;
    }
    QString errorMessage;
    XmlNodePtr xmlNode = XmlNode::read(&file, errorMessage);
    if(!xmlNode)
    {
      QMessageBox::critical(this , tr("Open file - GROOPS"), errorMessage);
      return false;
    }

    try
    {
      createTree(fileName, QFileInfo(fileName).dir(), xmlNode);
    }
    catch(std::exception &e)
    {
      QMessageBox::critical(this, tr("Open file - GROOPS"), tr("Cannot read file '%1':\n%2").arg(fileName, QString::fromStdString(e.what())));
      return false;
    }

    _caption = QFileInfo(fileName).fileName();
    if(fileWatcher.files().size()) fileWatcher.removePaths(fileWatcher.files());
    fileWatcher.addPath(fileName);
    emit fileChanged(caption(), fileName, isClean());
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool Tree::getValidLabelDialog(const QString &title, const QString &defaultLabel, QString &newLabel)
{
  try
  {
    // check label
    QRegularExpression regex("^[a-zA-Z]([_a-zA-Z0-9])*$");
    if(regex.match(newLabel).hasMatch())
      return true;

    bool ok = true;
    newLabel = QInputDialog::getText(this, title, tr("Name of variable:"), QLineEdit::Normal, defaultLabel, &ok);

    // check if its a valid label
    while(ok && !regex.match(newLabel).hasMatch())
      newLabel = QInputDialog::getText(this, title, tr("Name is invalid (only letters and digits allowed)!\nChoose another name:"), QLineEdit::Normal, newLabel, &ok);
    return ok;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::addProgram(const QString &name)
{
  try
  {
    for(auto &targetElement : rootElement->children())
      if(dynamic_cast<TreeElementAdd*>(targetElement) && (targetElement->type() == "programType"))
      {
        undoStack->beginMacro("add program "+name);
        TreeElement *elementProgram = rootElement->addChild(targetElement, "programType", "", XmlNodePtr(nullptr));
        if(elementProgram)
          elementProgram->changeSelectedIndex(elementProgram->findValueIndex(name));
        undoStack->endMacro();
        break;
      }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

// mime data <-> XML of the element
// --------------------------------
static const char *mimeFormatString = "application/x-groops"; //"text/plain";

static QMimeData *createMimeData(const TreeElement *element)
{
  try
  {
    if(element->type().isEmpty())
      return nullptr;
    XmlNodePtr xmlNode = element->createXmlTree(true/*createRootEvenIfEmpty*/);
    if(!xmlNode)
      return nullptr;
    writeAttribute(xmlNode, "xsdType", element->type());

    // create xml text
    QString xmlData;
    QTextStream stream(&xmlData, QIODevice::WriteOnly);
    XmlNode::write(stream, xmlNode, true/*writeCommentsAsElements*/);

    // create mime data
    QMimeData *mimeData = new QMimeData;
    mimeData->setData(mimeFormatString, xmlData.toUtf8());
    return mimeData;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

static bool fromMimeData(const QMimeData *mimeData, XmlNodePtr &xmlNode, QString &type, QString &label)
{
  try
  {
    if(!mimeData || !mimeData->hasFormat(mimeFormatString)) // no clipboard data on some platforms
      return false;
    // create xmlData from MIME data
    QString errorMessage;
    xmlNode = XmlNode::read(mimeData->data(mimeFormatString), errorMessage);
    if(!xmlNode)
      return false;
    readAttribute(xmlNode, "xsdType", type);
    readAttribute(xmlNode, "label",   label);
    if(!label.isEmpty())
      writeAttribute(xmlNode, "label", label);
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

void Tree::updateActions()
{
  try
  {
    if(!isCurrent()) // the actions are shared by all trees
      return;
    actionList.fileShowInManagerAction->setEnabled(!fileName().isEmpty());
    if(!selectedElement()) // nothing selected -> element actions are not possible
    {
      actionList.editCutAction              ->setEnabled(false);
      actionList.editCopyAction             ->setEnabled(false);
      actionList.editPasteAction            ->setEnabled(false);
      actionList.editPasteOverwriteAction   ->setEnabled(false);
      actionList.editAddAction              ->setEnabled(false);
      actionList.editRemoveAction           ->setEnabled(false);
      actionList.editAddVariableAction      ->setEnabled(false);
      actionList.editSetLoopAction          ->setEnabled(false);
      actionList.editSetConditionAction     ->setEnabled(false);
      actionList.editEnabledAction          ->setEnabled(false);
      actionList.editRenameAction           ->setEnabled(false);
      actionList.editUpdateNameAction       ->setEnabled(false);
      actionList.editAddCommentAction       ->setEnabled(false);
      actionList.editOpenExternallyAction   ->setEnabled(false);
      actionList.editShowInManagerAction    ->setEnabled(false);
      return;
    }
    TreeElement        *element       = selectedElement();
    TreeElementComplex *parentElement = element->parentElement;

    // test content of clipboard
    QString    type, label;
    XmlNodePtr xmlNode;
    bool isClipboard = fromMimeData(QApplication::clipboard()->mimeData(), xmlNode, type, label);
    bool canCopy = !element->type().isEmpty() && element->createXmlTree(true);

    actionList.editCutAction              ->setEnabled(canCopy && ((parentElement && parentElement->canRemoveChild(element)) || dynamic_cast<TreeElementLoopCondition*>(element)));
    actionList.editCopyAction             ->setEnabled(canCopy);
    actionList.editPasteAction            ->setEnabled(isClipboard && (parentElement && parentElement->canAddChild(element, type, label)));
    actionList.editPasteOverwriteAction   ->setEnabled(isClipboard && element->canOverwrite(type));
    actionList.editAddAction              ->setEnabled(parentElement && parentElement->canAddChild(element, element->type(), element->label()));
    actionList.editRemoveAction           ->setEnabled((parentElement && parentElement->canRemoveChild(element)) || dynamic_cast<TreeElementLoopCondition*>(element));
    actionList.editAddVariableAction      ->setEnabled(element->isEditable() && (parentElement || dynamic_cast<TreeElementLoopCondition*>(element)));
    actionList.editSetLoopAction          ->setEnabled(element->canSetLoop());
    actionList.editSetConditionAction     ->setEnabled(element->canSetCondition());
    actionList.editEnabledAction          ->setEnabled(element->canDisabled());
    actionList.editEnabledAction          ->setChecked(!element->disabled());
    actionList.editEnableAllAction        ->setEnabled(true);
    actionList.editDisableAllAction       ->setEnabled(true);
    actionList.editRenameAction           ->setEnabled(element->canRename());
    actionList.editUpdateNameAction       ->setEnabled(element->canUpdateName());
    actionList.editAddCommentAction       ->setEnabled(parentElement && parentElement->canAddChild(element, "COMMENT", ""));
    actionList.editCollapseAllAction      ->setEnabled(true);
    TreeElementFileName *fileNameElement = dynamic_cast<TreeElementFileName*>(element);
    actionList.editOpenExternallyAction   ->setEnabled(fileNameElement && QFileInfo(addWorkingDirectory(fileNameElement->selectedResult())).isFile());
    actionList.editShowInManagerAction    ->setEnabled(fileNameElement && QFileInfo(addWorkingDirectory(fileNameElement->selectedResult())).dir().exists());
    actionList.helpOpenDocumentationAction->setEnabled(true);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/**** slots ************************************/
/***********************************************/

bool Tree::fileSave()
{
  try
  {
    if(!isCurrent())
      return false;

    if(fileName().isEmpty())
      return fileSaveAs();

    if(fileWatcher.files().size()) fileWatcher.removePaths(fileWatcher.files());
    try
    {
      XmlNodePtr xmlNode = rootElement->createXmlTree();
      writeAttribute(xmlNode, "xmlns:xsi", "http://w3.org");
      writeAttribute(xmlNode, "xsi:noNamespaceSchemaLocation", _fileInfoSchema.fileName());
      if(!schema().root->version.isEmpty())
        writeAttribute(xmlNode, "schemaVersion", schema().root->version);
      if(!schema().root->gitHash.isEmpty())
        writeAttribute(xmlNode, "gitHash", schema().root->gitHash);
      XmlNode::writeFile(fileName(), xmlNode);
    }
    catch(std::exception &e)
    {
      fileWatcher.addPath(fileName());
      QMessageBox::critical(this, tr("Save file - GROOPS"), tr("Cannot save file '%1':\n%2").arg(fileName(), QString::fromStdString(e.what())));
      return false;
    }
    undoStack->setClean();
    fileWatcher.addPath(fileName());
    emit fileChanged(caption(), fileName(), isClean());
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool Tree::fileSaveAs()
{
  try
  {
    if(!isCurrent())
      return false;

    // Open file selector
    QString name = _fileName;
    if(name.isEmpty())
      name = settings.value("files/workingDirectory").toString(); // selector starts in default working directory
    name = QFileDialog::getSaveFileName(this, tr("Save file - GROOPS"), name, tr("XML files (*.xml)"));
    if(name.isEmpty())
      return false;
    if(!name.endsWith(".xml", Qt::CaseInsensitive))
    {
      name += ".xml";
      // the dialog has only checked the name without extension
      if(QFileInfo::exists(name) && (QMessageBox::question(this, tr("Save file - GROOPS"), tr("File '%1' already exists.\nDo you want to replace it?").arg(name)) != QMessageBox::Yes))
        return false;
    }

    const QString oldFileName         = _fileName;
    const QString oldCaption          = _caption;
    const QDir    oldWorkingDirectory = workingDirectory;
    _fileName         = name;
    _caption          = QFileInfo(name).fileName();
    workingDirectory  = QFileInfo(name).dir();
    if(fileSave())
      return true;

    // not saved: keep the previous name
    _fileName        = oldFileName;
    _caption         = oldCaption;
    workingDirectory = oldWorkingDirectory;
    if(fileWatcher.files().size()) fileWatcher.removePaths(fileWatcher.files());
    fileWatcher.addPath(fileName());
    return false;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::fileRun()
{
  try
  {
    if(!isCurrent())
      return;

    // file must be saved first
    // ------------------------
    if(!isClean() || fileName().isEmpty())
    {
      const QString text = fileName().isEmpty() ? tr("File '%1' has not been saved yet.\nYou have to save it first.") :
                                                  tr("File '%1' was changed.\nYou have to save it first.");
      QMessageBox::StandardButton button = QMessageBox::warning(this, tr("Run file - GROOPS"), text.arg(caption()),
                                                                QMessageBox::Save | QMessageBox::Cancel, QMessageBox::Save);
      if((button != QMessageBox::Save) || !fileSave())
        return;
    }

    // execute dialog
    // --------------
    ExecuteDialog dialog(this, this);
    if(!dialog.exec())
      return;

    // create execute command
    // ----------------------
    QStringList commandList  = settings.value("execute/commands").toStringList();
    int         commandIndex = settings.value("execute/commandIndex", int(0)).toInt();
    if((commandIndex<0) || (commandIndex>=commandList.size()) || commandList[commandIndex].trimmed().isEmpty())
    {
      if(QMessageBox::warning(this, tr("Run file - GROOPS"), tr("No valid command is selected.\nDo you want to edit the commands?"),
                              QMessageBox::Yes | QMessageBox::No, QMessageBox::Yes) == QMessageBox::Yes)
      {
        SettingsCommandDialog dialog(this);
        dialog.exec();
      }
      return;
    }
    QString command = commandList[commandIndex];

    // replace placeholders %f and %w
    // ------------------------------
    const QString configFile = QDir::toNativeSeparators(fileName());
    if(settings.value("execute/useLogFile", false).toBool())
    {
      // prepend log file (consider possible quotes)
      const QString logFile = QDir::toNativeSeparators(settings.value("execute/logFile", QString("groops.log")).toString());
      command.replace(QRegularExpression(R"((["'\\]*)%f\1)"), // find quotes (before and after) like '%f', "%f", or \"%f\".
                      QStringLiteral(R"(--log \1%1\1 \1%2\1)").arg(QString(logFile).replace('\\', R"(\\)"), QString(configFile).replace('\\', R"(\\)")));
    }
    else
      command.replace("%f", configFile);
    command.replace("%w", QDir::toNativeSeparators(QDir::cleanPath(workingDirectory.absolutePath())));
    command.replace("%n", QString::number(settings.value("execute/processes", 4).toInt()));

    // execute command
    // ---------------
    QStringList arguments = QProcess::splitCommand(command);
    if(arguments.isEmpty())
      return;
    qInfo()<<"run command:"<<arguments;
    QProcess process;
    process.setWorkingDirectory(workingDirectory.absolutePath());
    process.setProgram(arguments.takeFirst());
    process.setArguments(arguments);
#ifdef _WIN32
    process.setCreateProcessArgumentsModifier([](QProcess::CreateProcessArguments *args)
    {
      args->flags                |= CREATE_NEW_CONSOLE;
      args->startupInfo->dwFlags &= ~STARTF_USESTDHANDLES;
    });
#endif
    if(!process.startDetached())
      QMessageBox::critical(this, tr("Run file - GROOPS"), tr("Cannot start command:\n%1").arg(command));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::fileShowInManager()
{
  if(isCurrent() && !fileName().isEmpty())
    QDesktopServices::openUrl(QUrl::fromLocalFile(QFileInfo(fileName()).absoluteDir().path()));
}

/***********************************************/

void Tree::editCut()
{
  try
  {
    if(!selectedElement())
      return;
    QMimeData *mimeData = createMimeData(selectedElement());
    if(!mimeData)
      return;

    if(dynamic_cast<TreeElementLoopCondition*>(selectedElement()))
      dynamic_cast<TreeElementLoopCondition*>(selectedElement())->affectedElement->removeLoopOrCondition(selectedElement());
    else if(selectedElement()->parentElement && selectedElement()->parentElement->canRemoveChild(selectedElement()))
      selectedElement()->parentElement->removeChild(selectedElement());
    else
    {
      delete mimeData;
      return;
    }

    QApplication::clipboard()->setMimeData(mimeData);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editCopy()
{
  try
  {
    if(!selectedElement())
      return;
    // copy to clipboard
    QMimeData *mimeData = createMimeData(selectedElement());
    if(mimeData)
      QApplication::clipboard()->setMimeData(mimeData);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editPaste()
{
  try
  {
    if(!selectedElement() || !selectedElement()->parentElement)
      return;
    // paste from clipboard
    QString    type, label;
    XmlNodePtr xmlNode;
    if(fromMimeData(QApplication::clipboard()->mimeData(), xmlNode, type, label))
      selectedElement()->parentElement->addChild(selectedElement(), type, label, xmlNode);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editPasteOverwrite()
{
  try
  {
    if(!selectedElement())
      return;
    // paste from clipboard
    QString    type, label;
    XmlNodePtr xmlNode;
    if(!fromMimeData(QApplication::clipboard()->mimeData(), xmlNode, type, label))
      return;
    selectedElement()->overwrite(type, xmlNode);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editAdd()
{
  try
  {
    TreeElement *element = selectedElement();
    if(!element || !element->parentElement)
      return;
    element->parentElement->addChild(element, element->type(), element->label(), element->createXmlTree(true/*createRootEvenIfEmpty*/));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editRemove()
{
  try
  {
    if(!selectedElement())
      return;

    if(QMessageBox::question(this , tr("Remove element - GROOPS"), tr("Do you really want to remove this element?"),
                             QMessageBox::Ok | QMessageBox::Cancel, QMessageBox::Ok) != QMessageBox::Ok)
      return;

    if(dynamic_cast<TreeElementLoopCondition*>(selectedElement()))
      dynamic_cast<TreeElementLoopCondition*>(selectedElement())->affectedElement->removeLoopOrCondition(selectedElement());
    else if(selectedElement()->parentElement && selectedElement()->parentElement->canRemoveChild(selectedElement()))
      selectedElement()->parentElement->removeChild(selectedElement());
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editAddVariable()
{
  try
  {
    TreeElement *element = selectedElement();
    if(!element)
      return;

    // find global element
    TreeElementGlobal *elementGlobal = nullptr;
    for(auto child : rootElement->children())
      if(dynamic_cast<TreeElementGlobal*>(child))
      {
        elementGlobal = dynamic_cast<TreeElementGlobal*>(child);
        break;
      }

    AddVariableDialog dialog(this, element->type(), element->name(),
                             !elementGlobal || dynamic_cast<TreeElementGlobal*>(element->parentElement)/*disablePlace*/,
                             dynamic_cast<TreeElementAdd*>(element)/*disableCreateLink*/, this);
    if(!dialog.exec())
      return;

    XmlNodePtr xmlNode;
    if(element->type() == dialog.type())
      xmlNode = element->createXmlTree(false/*createRootEvenIfEmpty*/);
    if(xmlNode)
    {
      xmlNode->setName(element->type());
      // remove loop, condition, ...
      QString loopLabel, conditionLabel, tmp;
      readAttribute(xmlNode, "label",     tmp);
      readAttribute(xmlNode, "disabled",  tmp);
      readAttribute(xmlNode, "loop",      loopLabel);
      readAttribute(xmlNode, "condition", conditionLabel);
      if(loopLabel      == "_localLoop_")      xmlNode->getChild("loopType");
      if(conditionLabel == "_localCondition_") xmlNode->getChild("conditionType");
      writeAttribute(xmlNode, "label", dialog.label());
    }

    TreeElement *targetElement = element;
    if(dialog.inGlobal() && elementGlobal)
      targetElement = elementGlobal->children().back();
    else if(dynamic_cast<TreeElementLoopCondition*>(element))
      targetElement = dynamic_cast<TreeElementLoopCondition*>(element)->affectedElement;
    if(!targetElement || !targetElement->parentElement)
      return;

    undoStack->beginMacro("add variable "+dialog.label());
    if(!targetElement->parentElement->addChild(targetElement, dialog.type(), dialog.label(), xmlNode))
    {
      // abort/end macro and overwrite it with empty command
      undoStack->endMacro();
      undoStack->undo();
      undoStack->push(new QUndoCommand);
      undoStack->undo();
      return;
    }

    // element will be linked
    if(dialog.setLink())
      element->changeSelectedLink(dialog.label());

    undoStack->endMacro();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editSetLoop()
{
  try
  {
    if(selectedElement() && selectedElement()->canSetLoop())
      selectedElement()->setLoop();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editSetCondition()
{
  try
  {
    if(selectedElement() && selectedElement()->canSetCondition())
      selectedElement()->setCondition();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editEnabled(bool checked)
{
  try
  {
    if(selectedElement())
      selectedElement()->setDisabled(!checked);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editEnableAll()
{
  try
  {
    if(!isCurrent())
      return;

    undoStack->beginMacro("enable all programs");
    for(auto &element : rootElement->children())
      if(element->disabled() && dynamic_cast<TreeElementProgram*>(element))
        element->setDisabled(false);
    undoStack->endMacro();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editDisableAll()
{
  try
  {
    if(!isCurrent())
      return;

    undoStack->beginMacro("disable all programs");
    for(auto &element : rootElement->children())
      if(!element->disabled() && dynamic_cast<TreeElementProgram*>(element))
        element->setDisabled(true);
    undoStack->endMacro();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editRename()
{
  try
  {
    if(!selectedElement() || !selectedElement()->canRename())
      return;

    QString newLabel;
    if(!getValidLabelDialog(tr("Rename variable - GROOPS"), selectedElement()->label(), newLabel))
      return;
    selectedElement()->rename(newLabel);
    updateActions();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editUpdateName()
{
  try
  {
    if(!selectedElement() || !selectedElement()->canUpdateName())
      return;
    selectedElement()->updateName();
    updateActions();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editAddComment()
{
  try
  {
    TreeElement *element = selectedElement();
    if(!element || !element->parentElement)
      return;
    element->parentElement->addChild(element, "COMMENT", "", nullptr);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editCollapseAll()
{
  try
  {
    if(!isCurrent())
      return;
    treeWidget->collapseAll();
    treeWidget->expand(treeWidget->model()->index(0,0));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editOpenExternally()
{
  try
  {
    if(selectedElement())
      QDesktopServices::openUrl(QUrl::fromLocalFile(addWorkingDirectory(selectedElement()->selectedResult())));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::editShowInManager()
{
  try
  {
    if(selectedElement())
      QDesktopServices::openUrl(QUrl::fromLocalFile(QFileInfo(addWorkingDirectory(selectedElement()->selectedResult())).absoluteDir().path()));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::helpShowDescriptions(bool state)
{
  settings.setValue("misc/showDescriptions", state);
  treeWidget->setColumnHidden(2, !state);
  if(!treeWidget->isColumnHidden(2))
    treeWidget->setColumnWidth(2, std::max(treeWidget->columnWidth(2), 100));
}

/***********************************************/

void Tree::helpShowResults(bool state)
{
  settings.setValue("misc/showResults", state);
  _showResults = state;
  if(rootElement)
    rootElement->createItem(nullptr, nullptr, true);
}

/***********************************************/

void Tree::helpOpenDocumentation()
{
  try
  {
    if(!isCurrent())
      return;

    QString path     = settings.value("files/documentationDirectory").toString()+"/";
    QString fileName = "index.html";
    TreeElement *element = selectedElement();
    if(element)
      fileName = ((dynamic_cast<TreeElementProgram*>(element) && !element->isLinked()) ? element->selectedValue() : element->type())+".html";

    // local documentation, otherwise online documentation
    if(QFileInfo::exists(path+fileName))
      QDesktopServices::openUrl(QUrl::fromLocalFile(path+fileName));
    else if(QFileInfo::exists(path+"index.html"))
      QDesktopServices::openUrl(QUrl::fromLocalFile(path+"index.html"));
    else if(QMessageBox::question(this, tr("Open documentation - GROOPS"), tr("No documentation found in '%1'.\nDo you want to open the online documentation?").arg(QDir::toNativeSeparators(path))) == QMessageBox::Yes)
      QDesktopServices::openUrl(QUrl("https://groops-devs.github.io/groops/html/"+fileName));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

int Tree::columnWidth(int column) const
{
  return treeWidget->columnWidth(column);
}

/***********************************************/

void Tree::setColumnWidth(int column, int width)
{
  treeWidget->setColumnWidth(column, width);
}

/***********************************************/
/**** Event-Handler ****************************/
/***********************************************/

void Tree::treeChanged()
{
  try
  {
    if(!rootElement)
      return;

    int brokenLinkCountOld = brokenLinkCount;
    int unknownCountOld    = unknownCount;
    int renamedCountOld    = renamedCount;
    int deprecatedCountOld = deprecatedCount;
    brokenLinkCount = unknownCount = renamedCount = deprecatedCount = 0;

    // recursively count elements
    std::function<void(const TreeElement *)> countElements = [&](const TreeElement *element)
    {
      if(!element || element->disabled())
        return;
      if(element->isBrokenLinked())
        brokenLinkCount++;
      if(dynamic_cast<const TreeElementUnknown*>(element) || element->isSelectionUnknown(element->selectedIndex()))
        unknownCount++;
      if(element->isRenamedInSchema() || element->isSelectionRenamedInSchema(element->selectedIndex()))
        renamedCount++;
      if(element->isDeprecated() || element->isSelectionDeprecated(element->selectedIndex()))
        deprecatedCount++;

      // check loop, condition, children
      countElements(element->loop);
      countElements(element->condition);
      if(dynamic_cast<const TreeElementComplex*>(element))
        for(const auto child : dynamic_cast<const TreeElementComplex*>(element)->children())
          countElements(child);
    };
    countElements(rootElement);

    labelBrokenLinks->setText((brokenLinkCount == 1)        ? tr("File contains 1 broken link.")                            : tr("File contains %1 broken links.").arg(brokenLinkCount));
    labelUnknownElements->setText((unknownCount == 1)       ? tr("File contains 1 unknown element.")                        : tr("File contains %1 unknown elements.").arg(unknownCount));
    labelSchemaRenamedElements->setText((renamedCount == 1) ? tr("File contains 1 element that was renamed in the schema.") : tr("File contains %1 elements that were renamed in the schema.").arg(renamedCount));
    labelDeprecatedElements->setText((deprecatedCount == 1) ? tr("File contains 1 deprecated element.")                     : tr("File contains %1 deprecated elements.").arg(deprecatedCount));
    if(!brokenLinkCount || (brokenLinkCount > brokenLinkCountOld)) barBrokenLinks->setVisible(brokenLinkCount);
    if(!unknownCount || (unknownCount > unknownCountOld))          barUnknownElements->setVisible(unknownCount);
    if(!renamedCount || (renamedCount > renamedCountOld))          barSchemaRenamedElements->setVisible(renamedCount);
    if(!deprecatedCount || (deprecatedCount > deprecatedCountOld)) barDeprecatedElements->setVisible(deprecatedCount);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::undoStackCleanChanged(bool clean)
{
  try
  {
    _isClean = clean;
    updateActions();
    emit fileChanged(caption(), fileName(), isClean());
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

void Tree::treeClipboardDataChanged()
{
  updateActions();
}

/***********************************************/

void Tree::treeContextMenuRequested(const QPoint &pos)
{
  try
  {
    TreeItem *item = dynamic_cast<TreeItem*>(treeWidget->itemAt(pos));
    if(!item)
      return;
    setSelectedItem(item);

    QMenu contextMenu(this);
    contextMenu.addAction(actionList.helpOpenDocumentationAction);
    contextMenu.addSeparator();
    contextMenu.addAction(actionList.editCutAction);
    contextMenu.addAction(actionList.editCopyAction);
    contextMenu.addAction(actionList.editPasteAction);
    contextMenu.addAction(actionList.editPasteOverwriteAction);
    contextMenu.addSeparator();
    contextMenu.addAction(actionList.editEnabledAction);
    contextMenu.addSeparator();
    contextMenu.addAction(actionList.editAddAction);
    contextMenu.addAction(actionList.editRemoveAction);
    contextMenu.addAction(actionList.editAddVariableAction);
    contextMenu.addAction(actionList.editAddCommentAction);
    contextMenu.addAction(actionList.editSetLoopAction);
    contextMenu.addAction(actionList.editSetConditionAction);
    contextMenu.addSeparator();
    contextMenu.addAction(actionList.editRenameAction);
    contextMenu.addAction(actionList.editUpdateNameAction);
    contextMenu.addAction(actionList.editOpenExternallyAction);
    contextMenu.addAction(actionList.editShowInManagerAction);
    contextMenu.exec(treeWidget->viewport()->mapToGlobal(pos)); // pos is relative to the viewport
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::treeCurrentItemChanged(QTreeWidgetItem *current, QTreeWidgetItem */*previous*/)
{
  try
  {
    setSelectedItem(dynamic_cast<TreeItem*>(current));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::treeItemSelectionChanged()
{
  // catch edge case where clicked item changes because editor is removed from item above and therefore vertical position changes
  const QSignalBlocker blocker(treeWidget);
  for(QTreeWidgetItem *item : treeWidget->selectedItems())
    item->setSelected(item == selectedItem());
  if(selectedItem())
    selectedItem()->setSelected(true);
}

/***********************************************/

void Tree::treeItemClicked(QTreeWidgetItem *item, int column)
{
  try
  {
    if(column != 1) // value column?
      return;
    if(item != _selectedItem)
      setSelectedItem(dynamic_cast<TreeItem*>(item));
    if(_selectedItem)
      _selectedItem->setFocus();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::treeItemDoubleClicked(QTreeWidgetItem *item, int column)
{
  try
  {
    if(column != 3) // comment column?
      return;
    if(item != _selectedItem)
      setSelectedItem(dynamic_cast<TreeItem*>(item));
    if(_selectedItem && _selectedItem->treeElement()->canComment())
      _selectedItem->editComment();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

void Tree::barFileExternallyChangedReopen()
{
  if(fileOpen(fileName()))
    barFileExternallyChanged->setHidden(true);
}

/***********************************************/

static bool expandIf(TreeElement *element, const std::function<bool(TreeElement*)> &check)
{
  if(!element || !element->item() || element->disabled())
    return false;
  bool expandChild = FALSE;
  if(dynamic_cast<TreeElementComplex*>(element))
    for(auto child : dynamic_cast<TreeElementComplex*>(element)->children())
      expandChild = expandIf(child, check) || expandChild;
  expandChild = (element->loop      && expandIf(element->loop, check))      || expandChild;
  expandChild = (element->condition && expandIf(element->condition, check)) || expandChild;
  if(expandChild)
  {
    element->item()->setExpanded(true);
    return true;
  }
  return check(element);
}

/***********************************************/

void Tree::barBrokenLinksExpand()
{
  expandIf(rootElement, [](TreeElement *e){return e->isBrokenLinked();});
}

/***********************************************/

void Tree::barUnknownElementsExpand()
{
  expandIf(rootElement, [](TreeElement *e){return (dynamic_cast<TreeElementUnknown*>(e) || e->isSelectionUnknown(e->selectedIndex()));});
}

/***********************************************/

void Tree::barSchemaRenamedElementsExpand()
{
  expandIf(rootElement, [](TreeElement *e){return (e->isRenamedInSchema() || e->isSelectionRenamedInSchema(e->selectedIndex()));});
}

/***********************************************/

void Tree::barDeprecatedElementsExpand()
{
  expandIf(rootElement, [](TreeElement *e){return e->isDeprecated() || e->isSelectionDeprecated(e->selectedIndex());});
}

/***********************************************/

void Tree::barUnknownElementsRemoveAll()
{
  try
  {
    if(QMessageBox::question(this , tr("Remove all unknown elements - GROOPS"),
                             tr("Do you really want to remove all unknown elements?\n\nNotice: This will not affect unknown choices or programs."),
                             QMessageBox::Ok | QMessageBox::Cancel, QMessageBox::Ok) != QMessageBox::Ok)
      return;

    // recursive call, all removals in one undo step
    bool isMacroStarted = false;
    std::function<void(TreeElement*)> removeUnknown = [&](TreeElement *element)
    {
      if(dynamic_cast<TreeElementUnknown*>(element) && element->parentElement)
      {
        if(!isMacroStarted)
          undoStack->beginMacro("remove all unknown elements");
        isMacroStarted = true;
        element->parentElement->removeChild(element);
      }
      else
      {
        if(dynamic_cast<TreeElementComplex*>(element))
          for(UInt i=dynamic_cast<TreeElementComplex*>(element)->children().size(); i-->0;)
            removeUnknown(dynamic_cast<TreeElementComplex*>(element)->children().at(i));
        if(element->loop)
          for(UInt i=element->loop->children().size(); i-->0;)
            removeUnknown(element->loop->children().at(i));
        if(element->condition)
          for(UInt i=element->condition->children().size(); i-->0;)
            removeUnknown(element->condition->children().at(i));
      }
    };

    removeUnknown(rootElement);
    if(isMacroStarted)
      undoStack->endMacro();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void Tree::barSchemaRenamedElementsUpdateAll()
{
  // recursive call, all updates in one undo step
  bool isMacroStarted = false;
  std::function<void(TreeElement*)> updateName = [&](TreeElement *element)
  {
    if(element->canUpdateName())
    {
      if(!isMacroStarted)
        undoStack->beginMacro("update all renamed elements");
      isMacroStarted = true;
      element->updateName();
    }
    if(element->loop)      updateName(element->loop);
    if(element->condition) updateName(element->condition);
    if(dynamic_cast<TreeElementComplex*>(element))
      for(auto child : dynamic_cast<TreeElementComplex*>(element)->children())
        updateName(child);
  };

  updateName(rootElement);
  if(isMacroStarted)
    undoStack->endMacro();
}

/***********************************************/

void Tree::updateBarStyle()
{
  const QString highlightColor = palette().highlight().color().name().right(6);
  for(QFrame *bar : {barFileExternallyChanged, barBrokenLinks, barUnknownElements, barSchemaRenamedElements, barDeprecatedElements})
    bar->setStyleSheet(".QFrame { color: #"+highlightColor+"; background-color: #4d"+highlightColor+" }");
}

/***********************************************/

void Tree::changeEvent(QEvent *event)
{
  if(event->type() == QEvent::PaletteChange) // e.g. switch between light and dark mode
    updateBarStyle();
  QWidget::changeEvent(event);
}

/***********************************************/

void Tree::installEditorFilter(QWidget *editor)
{
  editor->installEventFilter(treeWidget);
}

/***********************************************/
/**** TreeWidget *******************************/
/***********************************************/

TreeWidget::TreeWidget(Tree *tree, TabEnvironment *tabEnvironment)
  : QTreeWidget(tree), tree(tree), tabEnvironment(tabEnvironment), dragElement(nullptr)
{
  try
  {
    setlocale(LC_NUMERIC, "C"); // force . as decimal separator for the GROOPS parser (QApplication sets the locale of the user)

    // init QTreeWidget
    // ----------------
    QStringList headerLabel;
    setHeaderLabels(headerLabel<<tr("Name")<<tr("Value")<<tr("Description")<<tr("Comment"));
    setAlternatingRowColors(true);
    setRootIsDecorated(false);
    setItemsExpandable(true);
    setSortingEnabled(false);
    setContextMenuPolicy(Qt::CustomContextMenu);
    setSelectionMode(QAbstractItemView::SingleSelection);
    header()->setStretchLastSection(true);
    header()->setSectionsMovable(false);
    viewport()->setAcceptDrops(true); // internal & external drag

    // set rectangular icon size
    // -------------------------
    QLabel *label = new QLabel(this);
    int height = label->sizeHint().height();
    setIconSize(QSize(2*height, height));
    delete label;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

QStringList TreeWidget::acceptedLocalFiles(QDropEvent *event)
{
  QStringList fileNames;
  if(!(event->possibleActions() & Qt::CopyAction))
    return fileNames;
  for(const QUrl &url : event->mimeData()->urls())
    if(url.isLocalFile())
      fileNames.push_back(url.toLocalFile());
  if(!fileNames.isEmpty())
  {
    event->setDropAction(Qt::CopyAction);
    event->accept();
  }
  return fileNames;
}

/***********************************************/

bool TreeWidget::eventFilter(QObject *obj, QEvent *event)
{
  if(event->type() == QEvent::KeyPress)
  {
    QKeyEvent *keyEvent = static_cast<QKeyEvent*>(event);
    if(keyEvent->key() == Qt::Key_Tab || keyEvent->key() == Qt::Key_Backtab  ||
      (keyEvent->modifiers() == Qt::ControlModifier && keyEvent->key() == Qt::Key_Space))
    {
      if((keyEvent->key() != Qt::Key_Space) && qobject_cast<QAbstractSpinBox*>(obj)) // Tab steps through the sections of the date/time editor
        return QTreeWidget::eventFilter(obj, event);
      keyPressEvent(keyEvent);
      return true;
    }
  }

  // mouse wheel over an editor without focus scrolls the tree instead of changing the value
  if((event->type() == QEvent::Wheel) && (static_cast<QWheelEvent*>(event)->modifiers() != Qt::ControlModifier))
  {
    QWidget *editor = qobject_cast<QWidget*>(obj);
    if((qobject_cast<QComboBox*>(obj) || qobject_cast<QAbstractSpinBox*>(obj)) && !editor->hasFocus())
    {
      event->ignore(); // ignored wheel events are passed on to the parent widgets up to the viewport
      return true;
    }
  }

  // standard event processing
  return QTreeWidget::eventFilter(obj, event);
}

/***********************************************/

// Key events
// ----------
void TreeWidget::keyPressEvent(QKeyEvent *event)
{
  try
  {
    Qt::KeyboardModifiers modifiers = QApplication::keyboardModifiers();
    QModelIndex index = currentIndex();
    QModelIndex newIndex;
    const int columnEditor = 1;

    auto setNewIndex = [&] ()
    {
      if(newIndex.isValid())
      {
        setCurrentIndex(newIndex);
        TreeItem *item = dynamic_cast<TreeItem*>(currentItem());
        if(item)
          item->setFocus();
      }
    };

    // Enter: Switch focus from tree to input field of selected row
    if(event->key() == Qt::Key_Enter || event->key() == Qt::Key_Return)
    {
      newIndex = index.sibling(index.row(), columnEditor);
      setNewIndex();
    }

    // Escape: Switch focus from input field back to tree
    else if(event->key() == Qt::Key_Escape)
      setFocus();

    // Ctrl+Space: Interact with the element (fileName/program: open dialog, time: switch focus)
    else if(modifiers.testFlag(Qt::ControlModifier) && event->key() == Qt::Key_Space)
    {
      TreeItem *item = dynamic_cast<TreeItem*>(currentItem());
      if(item)
        item->treeElement()->interact();
    }

    // Ctrl+Tab: Next tab
    else if(event->matches(QKeySequence::NextChild))
      tabEnvironment->setCurrentIndex((tabEnvironment->currentIndex()+1) % tabEnvironment->count());
    // Ctrl+Shift+Tab: Previous tab
    else if(event->matches(QKeySequence::PreviousChild))
      tabEnvironment->setCurrentIndex((tabEnvironment->currentIndex()-1+tabEnvironment->count()) % tabEnvironment->count());

    // Tab: Next sibling element (or next sibling of parent if there is no next sibling, or next child otherwise)
    else if(event->key() == Qt::Key_Tab && !event->matches(QKeySequence::NextChild))
    {
      if(index.column() != columnEditor)
        newIndex = index.sibling(index.row(), columnEditor);
      else
      {
        newIndex = index.sibling(index.row()+1, columnEditor);
        if(!newIndex.isValid())
        {
          newIndex = index.parent().sibling(index.parent().row()+1, columnEditor);
          if(!newIndex.isValid())
            newIndex = model()->index(0, columnEditor, index);
        }
      }
      setNewIndex();
    }

    // Shift+Tab: Previous sibling element (or parent if there is no previous sibling)
    else if(event->key() == Qt::Key_Backtab && !event->matches(QKeySequence::PreviousChild))
    {
      if(index.row() == 0)
        newIndex = index.parent().sibling(index.parent().row(), 1);
      else
        newIndex = index.sibling(index.row()-1, 1);
      setNewIndex();
    }

    // Ctrl+Shift+Up/Down: Move element
    else if(modifiers.testFlag(Qt::ControlModifier) && modifiers.testFlag(Qt::ShiftModifier) && (event->key() == Qt::Key_Up || event->key() == Qt::Key_Down))
    {
      TreeItem *item = dynamic_cast<TreeItem*>(currentItem());
      if(item && item->treeElement()->parentElement)
      {
        TreeElement *element = item->treeElement();
        auto children = element->parentElement->children();
        auto iter = std::find(children.begin(), children.end(), element);
        if((event->key() == Qt::Key_Up) && (iter != children.begin()))
          element->parentElement->moveChild(*(--iter), element);
        else if((event->key() == Qt::Key_Down) && (++iter != children.end()) && (++iter != children.end()))
          element->parentElement->moveChild(*iter, element);
      }
    }

    // other key
    else
      QTreeWidget::keyPressEvent(event);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

// Drag & Drop events
// ------------------
void TreeWidget::mousePressEvent(QMouseEvent *event)
{
  try
  {
    if(event->button() == Qt::LeftButton)
      dragStartPosition = event->pos();
    QTreeWidget::mousePressEvent(event); // the orginal event handler
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeWidget::mouseMoveEvent(QMouseEvent *event)
{
  try
  {
    // is there a movement with pressed left button?
    if((!(event->buttons() & Qt::LeftButton)) ||
       ((event->pos()-dragStartPosition).manhattanLength() < QApplication::startDragDistance()))
    {
      QTreeWidget::mouseMoveEvent(event);  // the orginal event handler
      return;
    }

    // is position not over an item?
    TreeItem *item = dynamic_cast<TreeItem*>(itemAt(dragStartPosition));
    if(!item || !item->treeElement() || !item->treeElement()->parentElement)
    {
      QTreeWidget::mouseMoveEvent(event);  // the orginal event handler
      return;
    }

    // start drag
    // ----------
    QMimeData *mimeData = createMimeData(item->treeElement());
    if(!mimeData)
    {
      QTreeWidget::mouseMoveEvent(event);  // the orginal event handler
      return;
    }

    // perform drag
    dragElement = item->treeElement();
    QDrag *drag = new QDrag(this);
    drag->setMimeData(mimeData);
    Qt::DropAction result;
    if(dragElement->parentElement->canRemoveChild(dragElement))
      result = drag->exec(Qt::MoveAction|Qt::CopyAction, Qt::MoveAction);
    else
      result = drag->exec(Qt::CopyAction);

    // delete element from source if its moved
    if(dragElement && (result == Qt::MoveAction))
      dragElement->parentElement->removeChild(dragElement);
    dragElement = nullptr;

    event->accept();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeWidget::dragEnterEvent(QDragEnterEvent *event)
{
  try
  {
    // file names?
    if(!acceptedLocalFiles(event).isEmpty())
      return;

    if(event->mimeData()->hasFormat(mimeFormatString))
      event->acceptProposedAction();
    else
      event->ignore();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeWidget::dragMoveEvent(QDragMoveEvent *event)
{
  try
  {
    // file names?
    if(!acceptedLocalFiles(event).isEmpty())
      return;

    // is position over an item?
    // copying needs the Ctrl key, unless copying is the only possible action (element cannot be removed from its source)
    XmlNodePtr xmlNode;
    QString    type, label;
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
    TreeItem *item = dynamic_cast<TreeItem*>(itemAt(event->position().toPoint()));
    if(item && fromMimeData(event->mimeData(), xmlNode, type, label) &&
       item->treeElement()->parentElement && item->treeElement()->parentElement->canAddChild(item->treeElement(), type, label) &&
       !((event->proposedAction() == Qt::CopyAction) && !(event->modifiers() & Qt::ControlModifier) && (event->possibleActions() & Qt::MoveAction)))
#else
    TreeItem *item = dynamic_cast<TreeItem*>(itemAt(event->pos()));
    if(item && fromMimeData(event->mimeData(), xmlNode, type, label) &&
       item->treeElement()->parentElement && item->treeElement()->parentElement->canAddChild(item->treeElement(), type, label) &&
       !((event->proposedAction() == Qt::CopyAction) && !(event->keyboardModifiers() & Qt::ControlModifier) && (event->possibleActions() & Qt::MoveAction)))
#endif
    {
      // check if element tried to move into itself or its children
      if(dragElement && (event->source() == this) && (event->possibleActions() & Qt::MoveAction))
      {
        for(auto parent = item->treeElement(); parent; parent = parent->parentElement)
          if(parent == dragElement)
          {
            event->ignore();
            return;
          }
      }

      event->acceptProposedAction();
      return;
    }

    event->ignore();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeWidget::dropEvent(QDropEvent *event)
{
  try
  {
    // file names?
    const QStringList fileNames = acceptedLocalFiles(event);
    if(!fileNames.isEmpty())
    {
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
      if((fileNames.size() == 1) && (event->modifiers() == Qt::ShiftModifier))
#else
      if((fileNames.size() == 1) && (event->keyboardModifiers() == Qt::ShiftModifier))
#endif
        tabEnvironment->fileOpenReplaceInTab(fileNames.front()); // replace current tab
      else
        for(const QString &fileName : fileNames)
          tabEnvironment->fileOpen(fileName);
      return;
    }

    // is position over an item?
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
    TreeItem *item = dynamic_cast<TreeItem*>(itemAt(event->position().toPoint()));
#else
    TreeItem *item = dynamic_cast<TreeItem*>(itemAt(event->pos()));
#endif
    XmlNodePtr xmlNode;
    QString    type, label;
    if(!item || !item->treeElement()->parentElement || !fromMimeData(event->mimeData(), xmlNode, type, label))
    {
      event->ignore();
      return;
    }

    TreeElement *targetElement = item->treeElement();
    // can directly moved?
    if(dragElement && (event->source() == this) && (event->dropAction() & Qt::MoveAction))
    {
      // check if element tried to move into itself or its children
      for(auto parent = targetElement; parent; parent = parent->parentElement)
        if(parent == dragElement)
        {
          event->ignore();
          return;
        }

      // move within same unbounded list
      // if(targetElement->parentElement->canMoveChild(targetElement, dragElement))
      // {
      //   targetElement->parentElement->moveChild(targetElement, dragElement);
      //   dragElement = nullptr;
      //   event->acceptProposedAction();
      //   return;
      // }

      tree->undoStack->beginMacro("move "+dragElement->name());
      dragElement->parentElement->removeChild(dragElement);
      if(!targetElement->parentElement->addChild(targetElement, type, label, xmlNode))
      {
        // abort/end macro and overwrite it with empty command
        tree->undoStack->endMacro();
        tree->undoStack->undo();
        tree->undoStack->push(new QUndoCommand);
        tree->undoStack->undo();
        event->ignore();
        return;
      }
      tree->undoStack->endMacro();
      dragElement = nullptr;
      event->acceptProposedAction();
      return;
    }

    // copy or external source
    if(targetElement->parentElement->addChild(targetElement, type, label, xmlNode))
      event->acceptProposedAction();
    else
      event->ignore();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
