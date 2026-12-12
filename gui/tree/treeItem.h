/***********************************************/
/**
* @file treeItem.h
*
* @brief Visible representation of an element as an item in the tree.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-07
*/
/***********************************************/

#ifndef __GROOPSGUI__TREEITEM__
#define __GROOPSGUI__TREEITEM__

#include <QTreeWidgetItem>
#include <QPointer>
#include "base/importGroops.h"

/***** TYPES ***********************************/

class  TreeElement;
class  CommentEditor;

/***** CLASS ***********************************/

class TreeItem : public QTreeWidgetItem
{
  TreeElement           *_treeElement;
  bool                   _isEditable;
  QIcon                   icon, iconDisabled;
  QPointer<QWidget>       valueEditor;
  QPointer<CommentEditor> commentEditor;

  void init(TreeElement *treeElement, bool isEditable);

  TreeItem(TreeElement *treeElement, QTreeWidget *parent, bool isEditable)                : QTreeWidgetItem(parent)        {init(treeElement, isEditable);}
  TreeItem(TreeElement *treeElement, TreeItem  *parent, bool isEditable)                  : QTreeWidgetItem()              {parent->insertChild(0,this); init(treeElement, isEditable);}
  TreeItem(TreeElement *treeElement, TreeItem  *parent, TreeItem *after, bool isEditable) : QTreeWidgetItem(parent, after) {init(treeElement, isEditable);}

  // adjust tooltip text
  QVariant data(int column, int role) const override;

public:
  virtual ~TreeItem();

  /** @brief Append a new item to the tree.
  * If parent==nullptr the element will be appended to root. */
  static TreeItem *newTreeItem(TreeElement *treeElement, TreeItem *parent, TreeItem *after, bool isEditable);

  bool isEditable() const {return _isEditable;}

  /** @brief The corresponding tree element. */
  TreeElement *treeElement() const {return _treeElement;}

  void updateIcon();
  void updateName();
  void updateValue();
  void updateAnnotation(const QString &text);
  void updateComment();

  void becomeCurrent();
  void lostCurrent();
  void setFocus();

  // for and search/replace
  void setSelection(int start, int length);
  void selection(int &start, int &length) const;

  void editComment();
};

/***********************************************/

#endif
