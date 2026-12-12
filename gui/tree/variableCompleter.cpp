/***********************************************/
/**
* @file variableCompleter.cpp
*
* @brief Auto completion of variables.
*
* @author Torsten Mayer-Guerr
* @date 2026-11-16
*/
/***********************************************/

#include <algorithm>
#include <functional>
#include <QCompleter>
#include <QEvent>
#include <QKeyEvent>
#include <QLineEdit>
#include <QHeaderView>
#include <QStandardItemModel>
#include <QTreeView>
#include <QScopedValueRollback>
#include <QSettings>
#include "tree/treeElement.h"
#include "tree/variableCompleter.h"

/***********************************************/

static bool isNameChar(QChar c) {return c.isLetterOrNumber() || (c == '_');}

/***********************************************/

// Start of the name of an open placeholder before cursor in text
static int prefixStartPos(const QString &text, int cursor, bool isNumericExpr)
{
  int start = std::clamp(cursor, 0, static_cast<int>(text.size()));
  while((start > 0) && isNameChar(text.at(start-1))) start--;
  if(isNumericExpr && (start < cursor)) return start; // variables in expressions do not need backets {}
  if((start == 0) || (text.at(start-1) != '{')) return -1;
  if((start >= 2) && (text.at(start-2) == '#')) return -1; // "#{" is an escaped bracket
  return start;
}

/***********************************************/

namespace
{
  /** @brief List of the variables valid at a value field, shown below the cursor when "{" is typed
  * Typing filters the list by the beginning of the name (by any part of the name, if no name begins with it).
  * Enter, Tab or a click inserts the name and the closing bracket; Esc, "}", a space or a click elsewhere close the list.
  * The input stays in the field: the list is a QCompleter, which passes the other keys on to the field. */
  class VarCompleter : public QObject
  {
    Q_OBJECT
  public:
    QCompleter         *completer;
    QPointer<QLineEdit> lineEdit;
    bool                isNumericExpr;
    bool                isReplacing      = false;
    int                 canceledStartPos = -1; // start of the placeholder whose list has been closed with Esc: not shown again while typing in it

    VarCompleter(QLineEdit *lineEdit, const TreeElement::Variables &variables, bool isNumericExpr);

    void updateVariables(const TreeElement::Variables &variables);

    /** @brief Shows, filters or hides the list for the text before the cursor; a hidden list is shown again only if @p mayOpen. */
    void textEdited(bool mayOpen);

    /** @brief Replaces the name of the open placeholder by @p name and closes it with "}" (if there is no "}" behind it). */
    void replace(const QString &name);
  };

  // Remembers that the list has been closed with Esc:
  // it is not shown again while typing in the same placeholder.
  class EscapeFilter : public QObject
  {
    QPointer<VarCompleter> completer;
  public:
    EscapeFilter(VarCompleter *completer) : QObject(completer), completer(completer) {}
    bool eventFilter(QObject *obj, QEvent *event) override
    {
      if((event->type() == QEvent::KeyPress) && static_cast<QKeyEvent*>(event)->matches(QKeySequence::Cancel) && completer && completer->lineEdit)
        completer->canceledStartPos = prefixStartPos(completer->lineEdit->text(), completer->lineEdit->cursorPosition(), completer->isNumericExpr);
      return QObject::eventFilter(obj, event); // the completer closes the list
    }
  };
}

/***********************************************/
/***********************************************/

VarCompleter::VarCompleter(QLineEdit *lineEdit, const TreeElement::Variables &variables, bool isNumericExpr)
  : QObject(lineEdit), lineEdit(lineEdit), isNumericExpr(isNumericExpr)
{
  try
  {
    completer = new QCompleter(new QStandardItemModel(1/*rows*/, 2/*cols*/), this);

    // name and [result] in columns
    QTreeView *popup = new QTreeView;
    popup->setFrameStyle(QFrame::Box);
    popup->setRootIsDecorated(false);
    popup->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
    popup->setHeaderHidden(true);
    popup->setUniformRowHeights(true);
    popup->setSelectionBehavior(QAbstractItemView::SelectRows);
    popup->setEditTriggers(QAbstractItemView::NoEditTriggers);
    popup->setTextElideMode(Qt::ElideMiddle);
    completer->setPopup(popup); // owned by the completer
    completer->setWidget(lineEdit);
    completer->setCompletionColumn(0);
    completer->setMaxVisibleItems(12);
    popup->installEventFilter(new EscapeFilter(this));

    connect(completer, qOverload<const QString&>(&QCompleter::activated), this, &VarCompleter::replace); // Enter, Tab, click
    connect(lineEdit, &QLineEdit::cursorPositionChanged, this, [this]() {textEdited(false);}); // e.g. the cursor has left the placeholder

    updateVariables(variables);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void VarCompleter::updateVariables(const TreeElement::Variables &variables)
{
  try
  {
    QList<std::pair<QString, QString>> rows;
    for(auto i=variables.varTypesValues.cbegin(), end=variables.varTypesValues.cend(); i!=end; ++i)
      if(!isNumericExpr || (i.value().first == "number_"))
        rows.append({i.key(), i.value().second});

    // add constants
    if(isNumericExpr)
      for(const QString &constant : QStringList{"pi()", "rho()", "nan()", "c()", "G()", "GM()", "R()"})
        rows.append({constant, QString::number(ExpressionVariable::parse(constant.toStdString(), VariableList()), 'g', 15)});

    std::stable_sort(rows.begin(), rows.end(), [](const auto &a, const auto &b) {return a.first.compare(b.first, Qt::CaseInsensitive) < 0;});
    dynamic_cast<QStandardItemModel*>(completer->model())->clear();
    const QBrush grey = lineEdit->palette().brush(QPalette::PlaceholderText);
    for(auto &row : rows)
    {
      QList<QStandardItem*> itemRow({new QStandardItem(row.first), new QStandardItem(row.second)});
      itemRow.at(1)->setForeground(grey);
      itemRow.at(1)->setToolTip(row.second);
      dynamic_cast<QStandardItemModel*>(completer->model())->appendRow(itemRow);
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void VarCompleter::textEdited(bool mayOpen)
{
  try
  {
    if(!lineEdit || isReplacing)
      return;
    const int start  = prefixStartPos(lineEdit->text(), lineEdit->cursorPosition(), isNumericExpr);
    if(start != canceledStartPos)
      canceledStartPos = -1;                       // another placeholder
    if((start < 0) || (start == canceledStartPos)) // closed with Esc?
    {
      completer->popup()->hide();
      return;
    }
    if(!completer->popup()->isVisible() && !mayOpen)
      return;

    // filter: names beginning with the typed text, otherwise names containing it
    const QString prefix = lineEdit->text().mid(start, lineEdit->cursorPosition()-start);
    completer->setFilterMode(Qt::MatchStartsWith);
    completer->setCompletionPrefix(prefix);
    if(!completer->completionCount())
    {
      completer->setFilterMode(Qt::MatchContains);
      completer->setCompletionPrefix(prefix);
    }
    if(!completer->completionCount())
    {
      completer->popup()->hide();
      return;
    }

     // determine size and position of popup
    auto view = static_cast<QTreeView*>(completer->popup());
    QFontMetrics fm(lineEdit->font());
    QRect rect = lineEdit->inputMethodQuery(Qt::ImCursorRectangle).toRect();
    rect.adjust(fm.horizontalAdvance(lineEdit->text().left(start))
              - fm.horizontalAdvance(lineEdit->text().left(lineEdit->cursorPosition())), 0, 0, 0);
    rect.setWidth(view->size().width());
    completer->complete(rect);
    completer->popup()->setCurrentIndex(completer->completionModel()->index(0, 0)); // Enter inserts the first one
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void VarCompleter::replace(const QString &name)
{
  if(!lineEdit || name.isEmpty())
    return;
  const QString text   = lineEdit->text();
  int start  = prefixStartPos(text, lineEdit->cursorPosition(), isNumericExpr);
  if(start < 0) return;
  if(isNumericExpr && (start > 0) && (text.at(start-1) == '{')) start--; // variables in expressions do not need backets {}
  int end = lineEdit->cursorPosition();

  while((end < text.size()) && isNameChar(text.at(end))) end++; // the rest of a name behind the cursor is replaced as well
  if(!isNumericExpr && (end < text.size()) && (text.at(end) == '}')) end++;

  const QScopedValueRollback<bool> guard(isReplacing, true);
  lineEdit->setSelection(start, end-start);
  lineEdit->insert(name+(isNumericExpr ? "" : "}"));
  completer->popup()->hide();
}

/***********************************************/
/***********************************************/

void VariableCompleter::updateVariables(QLineEdit *lineEdit, const TreeElement::Variables &variables)
{
  if(!lineEdit)
    return;
  VarCompleter *completer = lineEdit->findChild<VarCompleter*>(nullptr, Qt::FindDirectChildrenOnly);
  if(completer)
    completer->updateVariables(variables);
}

/***********************************************/

void VariableCompleter::textEdited(QLineEdit *lineEdit, const TreeElement::Variables &variables, bool isNumericExpr)
{
  static QSettings settings;
  if(!lineEdit || !settings.value("misc/enabledVariableCompleter", true).toBool())
    return;
  VarCompleter *completer = lineEdit->findChild<VarCompleter*>(nullptr, Qt::FindDirectChildrenOnly);
  if(!completer && (prefixStartPos(lineEdit->text(), lineEdit->cursorPosition(), isNumericExpr) >= 0))
    completer = new VarCompleter(lineEdit, variables, isNumericExpr);
  if(completer)
    completer->textEdited(true);
}

/***********************************************/

#include "variableCompleter.moc"

/***********************************************/
