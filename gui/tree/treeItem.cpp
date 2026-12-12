/***********************************************/
/**
* @file treeItem.cpp
*
* @brief Visible representation of an element as an item in the tree.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-07
*/
/***********************************************/

#include <QtDebug>
#include <QApplication>
#include <QLineEdit>
#include <QTextEdit>
#include <QPainter>
#include <QAction>
#include "base/importGroops.h"
#include "tree/tree.h"
#include "tree/treeElement.h"
#include "tree/treeElementAdd.h"
#include "tree/treeElementComplex.h"
#include "tree/treeElementProgram.h"
#include "tree/treeElementLoopCondition.h"
#include "tree/treeElementComment.h"
#include "tree/treeElementUnknown.h"
#include "tree/treeElementInputfileVariables.h"
#include "tree/treeItem.h"

/***********************************************/
/***********************************************/

class CommentEditor : public QLineEdit
{
  TreeItem *item;

public:
  CommentEditor(TreeItem *item, const QString &text);
};

/***********************************************/
/***********************************************/

TreeItem *TreeItem::newTreeItem(TreeElement *treeElement, TreeItem *parent, TreeItem *after, bool isEditable)
{
  try
  {
    if(!treeElement)
      throw(Exception("TreeElement==nullptr"));
    TreeItem *item = nullptr;
    if(!parent)
      item = new TreeItem(treeElement, treeElement->tree->treeWidget, isEditable);
    else if(after)
      item = new TreeItem(treeElement, parent, after, isEditable);
    else
      item = new TreeItem(treeElement, parent, isEditable);
    return item;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeItem::init(TreeElement *treeElement, bool isEditable)
{
  try
  {
    class Icons
    {
    public:
      QIcon program, program_disabled;
      QIcon element, element_disabled;
      QIcon element_unbounded, element_unbounded_disabled;
      QIcon element_mustset;
      QIcon element_mustset_unbounded, element_mustset_unbounded_disabled;
      QIcon element_unknown, element_unknown_disabled;
      QIcon element_comment;
      QIcon loop_set, condition_set;
      QIcon link_file, link_file_disabled;
      QIcon link, link_disabled;

      Icons()
      {
        program                            = QIcon(":/icons/scalable/program.svg");
        program_disabled                   = QIcon(":/icons/scalable/program-disabled.svg");
        element                            = QIcon(":/icons/scalable/element.svg");
        element_disabled                   = QIcon(":/icons/scalable/element-disabled.svg");
        element_unbounded                  = QIcon(":/icons/scalable/element-unbounded.svg");
        element_unbounded_disabled         = QIcon(":/icons/scalable/element-unbounded-disabled.svg");
        element_mustset                    = QIcon(":/icons/scalable/element-mustset.svg");
        element_mustset_unbounded          = QIcon(":/icons/scalable/element-mustset-unbounded.svg");
        element_mustset_unbounded_disabled = QIcon(":/icons/scalable/element-mustset-unbounded-disabled.svg");
        element_unknown                    = QIcon(":/icons/scalable/element-unknown.svg");
        element_unknown_disabled           = QIcon(":/icons/scalable/element-unknown-disabled.svg");
        element_comment                    = QIcon(":/icons/scalable/element-comment.svg");
        loop_set                           = QIcon(":/icons/scalable/loop-set.svg");
        condition_set                      = QIcon(":/icons/scalable/condition-set.svg");
        link_file                          = QIcon(":/icons/scalable/link-file.svg");
        link_file_disabled                 = QIcon(":/icons/scalable/link-file-disabled.svg");
        link                               = QIcon(":/icons/scalable/link.svg");
        link_disabled                      = QIcon(":/icons/scalable/link-disabled.svg");
      }
    };

    static const Icons icons;

    this->_treeElement  = treeElement;
    this->_isEditable   = isEditable;

    if(dynamic_cast<TreeElementComment*>(treeElement))
      icon = iconDisabled = icons.element_comment;
    else if(dynamic_cast<TreeElementLoopCondition*>(treeElement) && (treeElement->type() == "loopType"))
      icon = iconDisabled = icons.loop_set;
    else if(dynamic_cast<TreeElementLoopCondition*>(treeElement) && (treeElement->type() == "conditionType"))
      icon = iconDisabled = icons.condition_set;
    else if(dynamic_cast<TreeElementInputfileVariables*>(treeElement))
    {
      icon         = icons.link_file;
      iconDisabled = icons.link_file_disabled;
    }
    else if(!treeElement->label().isEmpty())
    {
      icon         = icons.link;
      iconDisabled = icons.link_disabled;
    }
    else if(dynamic_cast<TreeElementProgram*>(treeElement))
    {
      icon         = icons.program;
      iconDisabled = icons.program_disabled;
    }
    else if(dynamic_cast<TreeElementAdd*>(treeElement))
      icon = iconDisabled = icons.element_unbounded;
    else if(dynamic_cast<TreeElementUnknown*>(treeElement))
    {
      icon         = icons.element_unknown;
      iconDisabled = icons.element_unknown_disabled;
    }
    else if(!treeElement->optional() && !treeElement->unbounded())
      icon = iconDisabled = icons.element_mustset;
    else if ((treeElement->optional()) && !treeElement->unbounded())
    {
      icon         = icons.element;
      iconDisabled = icons.element_disabled;
    }
    else if(!treeElement->optional() && treeElement->unbounded())
    {
      icon         = icons.element_mustset_unbounded;
      iconDisabled = icons.element_mustset_unbounded_disabled;
    }
    else if(treeElement->optional() && treeElement->unbounded())
    {
      icon         = icons.element_unbounded;
      iconDisabled = icons.element_unbounded_disabled;
    }

    updateIcon();
    updateName();
    updateValue();
    updateAnnotation(treeElement->annotation());
    updateComment();

    setFlags(Qt::ItemIsSelectable | Qt::ItemIsEnabled);

    if(!isEditable)
    {
      QPalette palette = QApplication::palette();
      for(UInt i=1; i<4; i++)
        setForeground(i, palette.brush(QPalette::Disabled, QPalette::Text));
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

TreeItem::~TreeItem()
{
  lostCurrent();
}

/***********************************************/

QVariant TreeItem::data(int column, int role) const
{
  if(role == Qt::ToolTipRole)
  {
    QFontMetrics fm(font(column));
    if(treeWidget()->columnWidth(column) < fm.boundingRect(text(column)).width()+7)
      return QVariant(text(column).replace(" [=", "\n[="));
  }

  return QTreeWidgetItem::data(column, role);
}

/***********************************************/

void TreeItem::updateIcon()
{
  QIcon baseIcon = (treeElement()->disabled()) ? iconDisabled : icon;

  if(treeElement()->isRenamedInSchema()) // add renamed icon to base icon
  {
    int iconHeight = treeWidget()->iconSize().height();
    QIcon renamedIcon(":/icons/scalable/edit-rename.svg");
    const qreal pixelRatio = treeWidget()->devicePixelRatio(); // sharp on high resolution screens
    QPixmap pixmap(QSize(2*iconHeight, iconHeight)*pixelRatio);
    pixmap.setDevicePixelRatio(pixelRatio);
    pixmap.fill(QColor(0,0,0,0));
    QPainter painter(&pixmap);
    painter.drawPixmap(0, 0, baseIcon.pixmap(iconHeight));
    painter.drawPixmap(iconHeight+2, 0, renamedIcon.pixmap(iconHeight));
    setIcon(0, pixmap);
  }
  else
    setIcon(0, baseIcon);
}

/***********************************************/

void TreeItem::updateName()
{
  QString text = treeElement()->name();
  if(treeElement()->loop)      text += " [loop]";
  if(treeElement()->condition) text += " [condition]";
  setText(0, text);
}

/***********************************************/

void TreeItem::updateValue()
{
  if(valueEditor)
    return;

  QString text   = treeElement()->selectedValue();
  QString result = treeElement()->selectedResult();
  if(treeElement()->tree->showResults() && !result.isEmpty() && (result != text) && (result != "{"+text+"}"))
    text += "   [="+result+"]";
  setText(1, text);
  QIcon icon;
  if(treeElement()->isBrokenLinked())
    icon = QIcon(":/icons/scalable/link-broken.svg");
  else if(treeElement()->isLinked())
    icon = QIcon(":/icons/scalable/link.svg");
  else if(dynamic_cast<TreeElementChoice*>(treeElement()) && dynamic_cast<TreeElementChoice*>(treeElement())->isSelectionRenamedInSchema(treeElement()->selectedIndex()))
    icon = QIcon(":/icons/scalable/edit-rename.svg");
  else if(dynamic_cast<TreeElementChoice*>(treeElement()) && dynamic_cast<TreeElementChoice*>(treeElement())->isSelectionUnknown(treeElement()->selectedIndex()))
    icon = QIcon(":/icons/scalable/element-unknown.svg");
  else if(dynamic_cast<TreeElementChoice*>(treeElement()) && dynamic_cast<TreeElementChoice*>(treeElement())->isSelectionDeprecated(treeElement()->selectedIndex()))
    icon = QIcon(":/icons/scalable/warning.svg");
  setIcon(1, icon);
}

/***********************************************/

void TreeItem::updateAnnotation(const QString &text)
{
  if(text.startsWith("[!]"))
  {
    setIcon(2, QIcon(":/icons/scalable/warning.svg"));
    setText(2, text.mid(3));
  }
  else
  {
    setIcon(2, QIcon());
    setText(2, text);
  }
}

/***********************************************/

void TreeItem::updateComment()
{
  if(commentEditor)
    return;
  setText(3, treeElement()->comment());
}

/***********************************************/

void TreeItem::becomeCurrent()
{
  try
  {
    treeWidget()->scrollToItem(this, QAbstractItemView::EnsureVisible);

    if(isEditable() && !valueEditor)
      valueEditor = treeElement()->createEditor();

    if(valueEditor)
    {
      // clear cell
      setText(1, "");
      setIcon(1, QIcon());
      // init widget
      treeWidget()->setItemWidget(this, 1, valueEditor);
    }

    treeElement()->startSelected();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeItem::lostCurrent()
{
  try
  {
    // the editors are removed: keep the keyboard focus in the tree
    const QWidget *focusWidget = QApplication::focusWidget();
    if(focusWidget)
    {
      if((valueEditor.data()   && ((valueEditor.data()   == focusWidget) || valueEditor.data()->  isAncestorOf(focusWidget))) ||
         (commentEditor.data() && ((commentEditor.data() == focusWidget) || commentEditor.data()->isAncestorOf(focusWidget))))
        treeWidget()->setFocus();
    }
    treeElement()->stopSelected();

    if(valueEditor && treeWidget())
    {
      treeWidget()->removeItemWidget(this, 1);
      valueEditor = nullptr;
      updateValue();
      setSizeHint(1, QSize());
    }
    if(commentEditor && treeWidget())
      treeWidget()->removeItemWidget(this, 3);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeItem::setFocus()
{
  try
  {
    if(valueEditor)
      valueEditor->setFocus();
    else
      treeWidget()->setFocus();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeItem::setSelection(int start, int length)
{
  try
  {
    if(!valueEditor || start < 0)
      return;

    QLineEdit *lineEdit = valueEditor->findChild<QLineEdit*>();
    if(lineEdit)
      lineEdit->setSelection(start, length);
    else if(QTextEdit *textEdit = qobject_cast<QTextEdit*>(valueEditor.data())) // comment
    {
      const int maxPosition = textEdit->document()->characterCount()-1;
      QTextCursor cursor = textEdit->textCursor();
      cursor.setPosition(std::min(start, maxPosition));
      cursor.setPosition(std::min(start+length, maxPosition), QTextCursor::KeepAnchor);
      textEdit->setTextCursor(cursor);
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeItem::selection(int &start, int &length) const
{
  try
  {
    start = -1;
    length = 0;
    if(!valueEditor)
      return;

    QLineEdit *lineEdit = valueEditor->findChild<QLineEdit*>();
    if(lineEdit)
    {
      start = lineEdit->selectionStart() >= 0 ? lineEdit->selectionStart() : lineEdit->cursorPosition();
      length = lineEdit->selectedText().size();
    }
    else if(QTextEdit *textEdit = qobject_cast<QTextEdit*>(valueEditor.data())) // comment
    {
      const QTextCursor cursor = textEdit->textCursor();
      start  = cursor.selectionStart();
      length = cursor.selectionEnd()-cursor.selectionStart();
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeItem::editComment()
{
  if(isEditable() && treeElement()->canComment())
    commentEditor = new CommentEditor(this, treeElement()->comment());
}

/***********************************************/
/***********************************************/

CommentEditor::CommentEditor(TreeItem *item_, const QString &text) : QLineEdit(text), item(item_)
{
  // ok
  connect(this, &QLineEdit::editingFinished, this, [this]()
  {
    item->treeElement()->setComment(this->text()); // apply text
    item->treeWidget()->removeItemWidget(item, 3);
    item->setText(3, item->treeElement()->comment());
  });

  // Escape cancels the editing
  QAction *actionCancel = new QAction(this);
  actionCancel->setShortcut(QKeySequence::Cancel);
  actionCancel->setShortcutContext(Qt::WidgetShortcut);
  addAction(actionCancel);

  connect(actionCancel, &QAction::triggered, this, [this]()
  {
    item->treeWidget()->removeItemWidget(item, 3);
    item->setText(3, item->treeElement()->comment());
    item->treeWidget()->setFocus();
  });

  item->setText(3, "");
  item->treeWidget()->setItemWidget(item, 3, this);
  setFocus();
  selectAll();
}

/***********************************************/
