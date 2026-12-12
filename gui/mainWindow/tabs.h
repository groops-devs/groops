/***********************************************/
/**
* @file tabs.h
*
* @brief Tab environment.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2011-07-16
*/
/***********************************************/

#ifndef __GROOPSGUI__TABS__
#define __GROOPSGUI__TABS__

#include <array>
#include <QTabWidget>
#include <QTabBar>
#include <QList>
#include <QSettings>
#include "base/importGroops.h"
#include "mainWindow/mainWindow.h"

/***** TYPES ***********************************/

class Tree;

/***** CLASS ***********************************/

class TabEnvironment : public QTabWidget
{
  Q_OBJECT

  ActionList  actionList;
  QSettings   settings;
  QUndoGroup *undoGroup;
  int         newFileCounter = 0;
  bool        isFullyLoaded  = false;
  bool        isApplyingColumnWidths = false;
  std::array<double, 3> relativeColumnWidth; // width of the first tree columns relative to the widget width

  friend class TabBar;

public:
  TabEnvironment(QWidget *parent, const ActionList &actionList, QUndoGroup *undoGroup);

  /** @brief Get the current selected tree. */
  Tree *currentTree() const;

  /** @brief Makes tree the current tree. */
  void setCurrentTree(Tree *tree);

  /** @brief List of all trees. */
  QList<Tree*> trees() const;

  /** @brief Saves the column widths in the settings. */
  void saveSettings();

private:
  Tree *treeAt(int index) const;

  /** @brief Creates a new tab.
  * Opens file if @a fileName is given.
  * @return success? */
  bool newTab(const QString &fileName);

  /** @brief Sets the column widths of @a tree from relativeColumnWidth. */
  void applyColumnWidths(Tree *tree);

public slots:
  /** @brief Creates a new empty tab.
  * @return success? */
  bool fileNew() {return newTab(QString());}

  /** @brief Open the file with @a fileName in a new tab.
  * If @a fileName is empty a file selector is opened.
  * If the file is already opened in another tab, this tab is selected instead.
  * @return success? */
  bool fileOpen(const QString &fileName = QString());

  /** @brief Open the file with @a fileName in the current tab.
  * If the file is already opened in another tab, this tab is selected instead.
  * The user is asked to save the old file before if necessary.
  * @return success? */
  bool fileOpenReplaceInTab(const QString &fileName);

  /** @brief Reload the file.
  * The user is asked to save the file before if necessary.
  * @return success? */
  bool fileReOpen();

  /** @brief Close the current tab.
  * The user is asked to save the file before if necessary.
  * @return success? */
  bool fileClose();

  /** @brief Close all but the current tab.
  * The user is asked to save the other files before if necessary. */
  void fileCloseOther();

  /** @brief Is it allowed to close the file?
  * The user is asked to save the file before if necessary.
  * @return allowed */
  bool okToAbandon();

signals:
  /** @brief This signal is emitted when tab is changed.
  * @param caption fileName without path or something like 'newX'.
  * @param fileName the current file (empty if file is new)
  * @param isClean no unsaved changes */
  void fileChanged(const QString &caption, const QString &fileName, bool isClean);

protected:
  void showEvent(QShowEvent *event) override;
  void resizeEvent(QResizeEvent *event) override;

private slots:
  void treeSectionResized(int logicalIndex, int /*oldSize*/, int newSize);
  void treeFileChanged(const QString &/*caption*/, const QString &fileName, bool isClean);
  void tabClose(int index);
  void tabChanged(int index);
};

/***********************************************/

// new tabBar implementation to implement context menu and double click
class TabBar : public QTabBar
{
  Q_OBJECT

public:
  explicit TabBar(TabEnvironment *tabEnvironment);

protected:
  void contextMenuEvent(QContextMenuEvent *e) override;
  void mouseDoubleClickEvent(QMouseEvent *e) override;
  void dragEnterEvent(QDragEnterEvent *event) override;
  void dragMoveEvent(QDragMoveEvent *event) override;
  void dropEvent(QDropEvent *event) override;
  void mousePressEvent(QMouseEvent *event) override;
  void mouseMoveEvent(QMouseEvent *event) override;

private:
  TabEnvironment *tabEnvironment;
  QPoint dragStartPosition;

  /** @brief Opens the file of tab @a index in a new instance of the GUI.
  * @return success? */
  bool openInNewWindow(int index);
};

/***********************************************/

#endif
