/***********************************************/
/**
* @file tree.h
*
* @brief Editable tree from XML schema.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-07
*/
/***********************************************/

#ifndef __GROOPSGUI__TREE__
#define __GROOPSGUI__TREE__

#include <QSettings>
#include <QTreeWidget>
#include <QAction>
#include <QDir>
#include <QUndoStack>
#include <QFileSystemWatcher>
#include "base/importGroops.h"
#include "base/schema.h"
#include "mainWindow/mainWindow.h"
#include "mainWindow/tabs.h"

/***** TYPES ***********************************/

class QFrame;
class QLabel;
class TreeItem;
class TreeElement;
class TreeElementGlobal;
class TreeElementComplex;
class TreeWidget;

/***** CLASS ***********************************/

class Tree: public QWidget
{
  Q_OBJECT

  QSettings      settings;
  ActionList     actionList;
  bool           _showResults  = true;
  bool           _isCurrent    = false; // set by TabEnvironment
  TreeItem      *_selectedItem = nullptr;
  QFileInfo      _fileInfoSchema;
  Schema         _schema;
  bool           _isClean = true;  // file is unchanged
  QString        _caption;         // fileName without path or something like 'newX'.
  QString        _fileName;        // absolute path
  QDir           workingDirectory;
  QFileSystemWatcher fileWatcher;

  bool readSchema();

  /** @brief Replaces the current tree and initializes variables, links, and items. */
  void createTree(const QString &fileName, const QDir &workingDirectory, XmlNodePtr xmlNode);

  friend class TreeItem;

public:
  Tree(QWidget *parent, const ActionList &actionList, TabEnvironment *tabEnvironment);
  virtual ~Tree();

  // public variables
  QUndoStack         *undoStack;
  TreeElementComplex *rootElement = nullptr;;

  const Schema &schema() const {return _schema;}

  /** @brief Is the tree selected?
  * Tree reacts in actions (like saveAs).  */
  bool isCurrent() {return _isCurrent;}

  /** @brief Sets the tree selected. */
  void setCurrent(bool isCurrent);

  /** @brief Sets the current TreeElement/TreeItem.
  * Creates the editor elements.
  * Updates the action list. */
  void setSelectedItem(TreeItem *item);

  /** @brief Gets the current TreeItem. */
  TreeItem *selectedItem() const {return _selectedItem;}

  /** @brief Gets the current TreeElement. */
  TreeElement *selectedElement() const;

  /** @brief Are results of links and expressions are shown?. */
  bool showResults() const {return _showResults;}

  /** @brief fileName without path or something like 'newX'. */
  QString caption() const {return _caption;}

  /** @brief the current fileName with absolute path. */
  QString fileName() const {return _fileName;}

  /** @brief Do both names refer to the same file? */
  static bool isSameFile(const QString &fileName1, const QString &fileName2);

  /** @brief makes the fileName absolute. */
  QString addWorkingDirectory(const QString &fileName) const;

  /** @brief makes the fileName relative to the working directory if possible. */
  QString stripWorkingDirectory(const QString &fileName) const;

  /** @brief Does the current file have no unsaved changes? */
  bool isClean() const {return _isClean;}

  /** @brief Is it allowed to close the file?
  * The user is asked to save the file before if necessary.
  * @return allowed */
  bool okToAbandon();

  /** @brief Creates a new empty tree.
  * The user is asked to save the old file before if necessary.
  * @return success? */
  bool fileNew(const QString &caption, bool askToSave=true);

  /** @brief Open the file with @a fileName.
  * If @a fileName is empty try to reload the current file.
  * The user is asked to save the old file before if necessary.
  * @return success? */
  bool fileOpen(QString fileName, bool askToSave=true);

  /** @brief Checks whether @a newLabel is valid.
  * Otherwise opens a QInputDialog with @a title and @a defaultLabel.
  * @return ok? */
  bool getValidLabelDialog(const QString &title, const QString &defaultLabel, QString &newLabel);

signals:
  /** @brief This signal is emitted when the file or status is changed.
  * @param caption fileName without path or something like 'newX'.
  * @param fileName the current file (empty if file is new)
  * @param isClean no unsaved changes */
  void fileChanged(const QString &caption, const QString &fileName, bool isClean);

public slots:
  void addProgram(const QString &name);

private:
  // enabling/disabling actions depending on the selected item
  void updateActions();

public slots:
  bool fileSave();
  bool fileSaveAs();
  void fileRun();
  void fileShowInManager();
  void editCut();
  void editCopy();
  void editPaste();
  void editPasteOverwrite();
  void editAdd();
  void editRemove();
  void editAddVariable();
  void editSetLoop();
  void editSetCondition();
  void editEnabled(bool checked);
  void editEnableAll();
  void editDisableAll();
  void editRename();
  void editUpdateName();
  void editAddComment();
  void editCollapseAll();
  void editOpenExternally();
  void editShowInManager();
  void helpShowDescriptions(bool);
  void helpShowResults(bool);
  void helpOpenDocumentation();

  // ========================================================

  // Layout
  // ------
  int  columnWidth(int column) const;
  void setColumnWidth(int column, int width);

signals:
  void sectionResized(int logicalIndex, int oldSize, int newSize);

private:
  QFrame     *barFileExternallyChanged;
  QFrame     *barBrokenLinks;
  QFrame     *barUnknownElements;
  QFrame     *barSchemaRenamedElements;
  QFrame     *barDeprecatedElements;
  QLabel     *labelBrokenLinks;
  QLabel     *labelUnknownElements;
  QLabel     *labelSchemaRenamedElements;
  QLabel     *labelDeprecatedElements;
  int         brokenLinkCount = 0, unknownCount = 0, renamedCount = 0, deprecatedCount = 0;
  TreeWidget *treeWidget;

  /** @brief Colors of the bars from the current palette. */
  void updateBarStyle();

protected:
  void changeEvent(QEvent *event) override;

public:
  void treeChanged();   // slot: called by TreeElements whenever unknowns or renamed could be changed

  /** @brief Installs the event filter of the tree widget (keyboard navigation, mouse wheel) on an editor widget.
   * This is necessary also for widgets inside of a layout widget, which is used as item widget. */
  void installEditorFilter(QWidget *editor);

private slots:
  void undoStackCleanChanged(bool clean);
  void treeClipboardDataChanged();
  void treeContextMenuRequested(const QPoint &pos);
  void treeCurrentItemChanged(QTreeWidgetItem *current, QTreeWidgetItem *previous);
  void treeItemSelectionChanged();
  void treeItemClicked       (QTreeWidgetItem *item, int column);
  void treeItemDoubleClicked (QTreeWidgetItem *item, int column);
  void barFileExternallyChangedReopen();
  void barBrokenLinksExpand();
  void barUnknownElementsExpand();
  void barSchemaRenamedElementsExpand();
  void barDeprecatedElementsExpand();
  void barUnknownElementsRemoveAll();
  void barSchemaRenamedElementsUpdateAll();
};

/***********************************************/

class TreeWidget: public QTreeWidget
{
  Q_OBJECT

  Tree           *tree;
  TabEnvironment *tabEnvironment;
  QPoint          dragStartPosition;
  TreeElement    *dragElement;

public:
  TreeWidget(Tree *tree, TabEnvironment *tabEnvironment);

  /** @brief Names of the dropped local files (web links etc. are ignored).
  * Accepts dropped local files as copy. */
  static QStringList acceptedLocalFiles(QDropEvent *event);

protected:
  bool eventFilter(QObject *obj, QEvent *event) override;
  bool focusNextPrevChild(bool /*next*/) override {return false;}
  void keyPressEvent  (QKeyEvent       *event) override;
  void mousePressEvent(QMouseEvent     *event) override;
  void mouseMoveEvent (QMouseEvent     *event) override;
  void dragEnterEvent (QDragEnterEvent *event) override;
  void dragMoveEvent  (QDragMoveEvent  *event) override;
  void dropEvent      (QDropEvent      *event) override;
};

/***********************************************/

#endif /* __GROOPSGUI__TREE__ */
