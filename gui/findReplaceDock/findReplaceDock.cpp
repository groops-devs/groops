/***********************************************/
/**
* @file findReplaceDock.cpp
*
* @brief Find/replace dock.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2013-10-30
*/
/***********************************************/

#include <QApplication>
#include <QTreeWidgetItemIterator>
#include <QUndoStack>
#include "base/importGroops.h"
#include "tree/tree.h"
#include "tree/treeElement.h"
#include "tree/treeElementComplex.h"
#include "tree/treeItem.h"
#include "mainWindow/mainWindow.h"
#include "findReplaceDock.h"
#include "ui_findReplaceDock.h"

/***********************************************/

FindReplaceDock::FindReplaceDock(MainWindow *parent) : QDockWidget(parent), ui(std::make_unique<Ui::FindReplaceDock>()), mainWindow(parent)
{
  ui->setupUi(this);

  connect(ui->editFind,           &QLineEdit::textEdited,    this, &FindReplaceDock::editFindTextChanged);
  connect(ui->editFind,           &QLineEdit::returnPressed, this, [this]() {if(!ui->editFind->text().isEmpty()) clickedNext();});
  connect(ui->checkBoxSearchName, &QCheckBox::toggled,       this, &FindReplaceDock::searchNameChanged);
  connect(ui->buttonNext,         &QPushButton::clicked,     this, &FindReplaceDock::clickedNext);
  connect(ui->buttonPrevious,     &QPushButton::clicked,     this, &FindReplaceDock::clickedPrevious);
  connect(ui->buttonReplace,      &QPushButton::clicked,     this, &FindReplaceDock::clickedReplace);
  connect(ui->buttonReplaceAll,   &QPushButton::clicked,     this, &FindReplaceDock::clickedReplaceAll);
}

/***********************************************/

FindReplaceDock::~FindReplaceDock() = default;

/***********************************************/

void FindReplaceDock::setFocusOnFind()
{
  ui->editFind->selectAll();
  ui->editFind->setFocus();
}

/***********************************************/

void FindReplaceDock::setFindText(const QString &text)
{
  ui->editFind->setText(text);
  editFindTextChanged(text);
}

/***********************************************/

QString FindReplaceDock::getFindText() const
{
  return ui->editFind->text();
}


/***********************************************/
/***********************************************/

void FindReplaceDock::editFindTextChanged(const QString &text)
{
  bool enable = !text.isEmpty();
  bool searchName = ui->checkBoxSearchName->isChecked();
  ui->buttonNext->setEnabled(enable);
  ui->buttonPrevious->setEnabled(enable);
  ui->buttonReplace->setEnabled(enable && !searchName);
  ui->buttonReplaceAll->setEnabled(enable && !searchName);
  ui->labelMessage->setText("");
}

/***********************************************/

void FindReplaceDock::searchNameChanged()
{
  bool enable = !ui->editFind->text().isEmpty();
  bool searchName = ui->checkBoxSearchName->isChecked();
  ui->editReplace->setEnabled(!searchName);
  ui->buttonReplace->setEnabled(enable && !searchName);
  ui->buttonReplaceAll->setEnabled(enable && !searchName);
}


/***********************************************/
/***********************************************/

void FindReplaceDock::clickedNext()
{
  findNext(true/*forwards*/);
}

/***********************************************/

void FindReplaceDock::clickedPrevious()
{
  findNext(false/*forwards*/);
}

/***********************************************/

void FindReplaceDock::clickedReplace()
{
  try
  {
    Tree *tree = mainWindow->getCurrentTree();
    if(!tree)
      return;
    TreeItem *treeItem = tree->selectedItem();
    if(!treeItem->treeElement()->isValueEditable() || treeItem->treeElement()->isLinked()) // nothing to replace selected
    {
      clickedNext();
      return;
    }

    const QRegularExpression regExp = getExpression();
    if(!isValidExpression(regExp))
      return;

    int start, length;
    treeItem->selection(start, length);
    QString text = treeItem->treeElement()->selectedValue();
    // selection must be a match of the expression, evaluated within the complete value (anchors, look behind)
    const QRegularExpressionMatch match = regExp.match(text, std::max(start, 0));
    if((start >= 0) && (length > 0) && match.hasMatch() && (match.capturedStart() == start) && (match.capturedLength() == length))
    {
      QString replacement = ui->editReplace->text();
      if(ui->checkBoxRegExp->isChecked()) // Expands back references \0 ... \99 of match in replacement
      {
        const int count = match.regularExpression().captureCount();
        for(int i=0; i<=count; i++)
          replacement.replace(QString("\\%1").arg(i), match.captured(i));
      }
      text.replace(start, length, replacement);
      if(text != treeItem->treeElement()->selectedValue()) // changed?
      {
        treeItem->treeElement()->changeSelectedValue(text);
        treeItem->setSelection(start, replacement.size()); // continue search behind the replacement
      }
    }
    clickedNext();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void FindReplaceDock::clickedReplaceAll()
{
  try
  {
    const QRegularExpression regExp = getExpression();
    if(!isValidExpression(regExp))
      return;
    const QString replaceStr = ui->editReplace->text();

    Tree *tree = mainWindow->getCurrentTree();
    if(!tree)
      return;

    int countElements = 0, countMatches = 0;
    for(QTreeWidgetItemIterator itemIter(tree->rootElement->item(), QTreeWidgetItemIterator::All); *itemIter; itemIter++)
    {
      TreeItem    *treeItem    = dynamic_cast<TreeItem*>(*itemIter);
      TreeElement *treeElement = treeItem ? treeItem->treeElement() : nullptr;
      if(!treeElement || !treeElement->isValueEditable() || treeElement->isLinked())
        continue;

      QString text = treeElement->selectedValue();
      text.replace(regExp, replaceStr);
      if(text != treeElement->selectedValue()) // change?
      {
        if(!countElements) // one undo step for all changes, opened with the first change only
          tree->undoStack->beginMacro(QString("replace all '%1'").arg(ui->editFind->text()));
        countElements++;
        for(auto matchIter = regExp.globalMatch(treeElement->selectedValue()); matchIter.hasNext(); matchIter.next())
          countMatches++;
        treeElement->changeSelectedValue(text);
      }
    }
    if(countElements)
      tree->undoStack->endMacro();

    if(countElements)
      ui->labelMessage->setText(QString("%1 matches replaced in %2 elements.").arg(countMatches).arg(countElements));
    else
      messageNotFound();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void FindReplaceDock::findNext(bool forwards)
{
  try
  {
    const QRegularExpression regExp = getExpression();
    if(!isValidExpression(regExp))
      return;
    bool searchName = ui->checkBoxSearchName->isChecked();

    Tree *tree = mainWindow->getCurrentTree();
    if(!tree)
      return;
    TreeItem *treeItemStart = tree->selectedItem();
    if(!treeItemStart)
      treeItemStart = tree->rootElement->item();

    QTreeWidgetItemIterator itemIter(treeItemStart, QTreeWidgetItemIterator::All);
    if(searchName)
      (forwards) ? itemIter++ : itemIter--; // start with next item to prevent lock

    bool wrap = false;
    for(;;)
    {
      if(!*itemIter) // last element? -> wrap search
      {
        if(wrap) // only once
          break;
        wrap = true;
        if(forwards)
          itemIter = QTreeWidgetItemIterator(tree->rootElement->item(), QTreeWidgetItemIterator::All);
        else // find last item
          for(QTreeWidgetItemIterator i(treeItemStart, QTreeWidgetItemIterator::All); *i; i++)
            itemIter = i;
      }

      TreeItem    *treeItem    = dynamic_cast<TreeItem*>(*itemIter);
      TreeElement *treeElement = treeItem ? treeItem->treeElement() : nullptr;
      if(treeElement && treeItem->treeElement()->isEditable())
      {
        if(searchName)
        {
          if(regExp.match(treeElement->name(), 0).hasMatch())
          {
            tree->setSelectedItem(treeItem);
            return;
          }
        } // search value
        else if(treeElement->isValueEditable() && !treeElement->isLinked() && treeElement->selectedValue().size())
        {
          int start, length, startMatch = -1;
          treeItem->selection(start, length);
          if(wrap && (treeItem == treeItemStart)) // start element after wrap -> search complete value
          {
            start  = -1;
            length = 0;
          }
          QRegularExpressionMatch match;
          if(forwards)
          {
            startMatch = treeElement->selectedValue().indexOf(regExp, std::max(start, 0)+length, &match);
            if((startMatch >= 0) && (startMatch == start) && !length && !match.capturedLength()) // same empty match again -> continue at next position
              startMatch = treeElement->selectedValue().indexOf(regExp, start+1, &match);
          }
          else if(start != 0)
            startMatch = treeElement->selectedValue().lastIndexOf(regExp, ((start>0) ? start : treeElement->selectedValue().size())-1, &match);
          if(startMatch >= 0)
          {
            tree->setSelectedItem(treeItem);
            treeItem->setSelection(startMatch, match.capturedLength());
            ui->labelMessage->setText("");
            return;
          }
        } // if(searchValue)
      } // if(treeItem)

      // next item
      (forwards) ? itemIter++ : itemIter--;
    } // for(;;)

    messageNotFound();
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
/***********************************************/

void FindReplaceDock::messageNotFound()
{
  ui->labelMessage->setText(QString("No matches found."));
  QApplication::beep();
}

/***********************************************/

QRegularExpression FindReplaceDock::getExpression() const
{
  QString pattern = ui->editFind->text();
  if(!ui->checkBoxRegExp->isChecked())
    pattern = QRegularExpression::escape(pattern);
  QRegularExpression regExp(pattern);
  if(!ui->checkBoxMatchCase->isChecked())
    regExp.setPatternOptions(QRegularExpression::CaseInsensitiveOption);
  return regExp;
}

/***********************************************/

bool FindReplaceDock::isValidExpression(const QRegularExpression &regExp)
{
  if(regExp.isValid())
    return true;
  ui->labelMessage->setText(QString("Invalid regular expression: %1").arg(regExp.errorString()));
  QApplication::beep();
  return false;
}

/***********************************************/
