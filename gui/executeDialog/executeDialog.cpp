/***********************************************/
/**
* @file executeDialog.cpp
*
* @brief Execute dialog.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-13
*
*/
/***********************************************/

#include "ui_executeDialog.h"
#include <QFileDialog>
#include <QSettings>
#include <QList>
#include <QCheckBox>
#include <QScreen>
#include "base/importGroops.h"
#include "tree/tree.h"
#include "tree/treeElement.h"
#include "tree/treeElementAdd.h"
#include "tree/treeElementProgram.h"
#include "settingsDialog/settingsCommandDialog.h"
#include "executeDialog.h"

/***********************************************/

ExecuteDialog::ExecuteDialog(Tree *tree, QWidget *parent)
  : QDialog(parent), ui(std::make_unique<Ui::ExecuteDialog>()), tree(tree)
{
  try
  {
    ui->setupUi(this);

    // restore size and position of window
    // -----------------------------------
    setMinimumSize(QGuiApplication::primaryScreen()->size()/4);
    if(!restoreGeometry(settings.value("executeDialog/geometry").toByteArray()))
      resize(minimumSizeHint()); // QDialog centers the window over its parent

    // init table
    // ----------
    ui->tableWidget->setHeaderLabels({"Program", "Comment"});
    ui->tableWidget->setColumnWidth(0, settings.value("executeDialog/columnWidth", 350).toInt());
    ui->tableWidget->setAlternatingRowColors(true);
    ui->tableWidget->setSelectionMode(QAbstractItemView::SingleSelection);

    // set rectangular icon size
    // -------------------------
    const int height = QCheckBox().sizeHint().height();
    ui->tableWidget->setIconSize(QSize(2*height, height));

    // fill list
    // ---------
    if(tree->rootElement)
      addChildren(ui->tableWidget->invisibleRootItem(), tree->rootElement);

    QStringList labelList;
    SettingsCommandDialog::readCommandList(labelList, commandList);

    ui->comboBoxCommand->addItems( labelList );
    ui->comboBoxCommand->setCurrentIndex( settings.value("execute/commandIndex", int(0)).toInt() );
    ui->checkBoxLogFile->setChecked( settings.value("execute/useLogFile", bool(false)).toBool() );
    ui->editorLogfile->setText( settings.value("execute/logFile", QString("groops.log")).toString() );
    ui->editorLogfile->setEnabled( ui->checkBoxLogFile->isChecked() );
    ui->buttonBrowseLogfile->setEnabled( ui->checkBoxLogFile->isChecked() );
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

ExecuteDialog::~ExecuteDialog() = default;

/***********************************************/

void ExecuteDialog::commandIndexChanged(int index)
{
  const bool enabled = ((0 <= index) && (index < commandList.size()) && (commandList.at(index).contains("%n")));
  ui->spinBoxProcesses->setEnabled(enabled);
  ui->spinBoxProcesses->setValue(enabled ? settings.value("execute/processes", int(4)).toInt() : int(0));
}

/***********************************************/

void ExecuteDialog::processesChanged(int i)
{
  if(ui->spinBoxProcesses->isEnabled())
    settings.setValue("execute/processes", i);
}

/***********************************************/

void ExecuteDialog::editCommand()
{
  try
  {
    settings.setValue("execute/commandIndex", ui->comboBoxCommand->currentIndex());

    SettingsCommandDialog dialog(this);
    dialog.exec();
    QStringList labelList;
    SettingsCommandDialog::readCommandList(labelList, commandList);

    ui->comboBoxCommand->clear();
    ui->comboBoxCommand->addItems( labelList );
    ui->comboBoxCommand->setCurrentIndex( settings.value("execute/commandIndex", int(0)).toInt() );
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ExecuteDialog::toggleLogfile()
{
  try
  {
    ui->editorLogfile->setEnabled( ui->checkBoxLogFile->isChecked() );
    ui->buttonBrowseLogfile->setEnabled( ui->checkBoxLogFile->isChecked() );
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ExecuteDialog::browseLogfile()
{
  try
  {
    QString name = tree->addWorkingDirectory(ui->editorLogfile->text());
    name = QFileDialog::getSaveFileName(this, tr("Choose logfile - GROOPS"),
                                        name, "", nullptr, QFileDialog::DontConfirmOverwrite);
    if(!name.isEmpty())
      ui->editorLogfile->setText(tree->stripWorkingDirectory(name));
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ExecuteDialog::clickedAll()
{
  try
  {
    for(int i=0; i<itemList.size(); i++)
      if(!itemList[i]->parent()) // only top level items
        itemList[i]->setCheckState(0, Qt::Checked);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/*******************************************************************************/

void ExecuteDialog::clickedNone()
{
  try
  {
    for(int i=0; i<itemList.size(); i++)
      if(!itemList[i]->parent()) // only top level items
        itemList[i]->setCheckState(0, Qt::Unchecked);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

bool ExecuteDialog::clickedApply()
{
  try
  {
    // enable/disable programs, all changes as one undo step
    bool changed = false;
    for(int i=0; i<programList.size(); i++)
    {
      const bool disabled = (itemList[i]->checkState(0) == Qt::Unchecked);
      if((programList[i]->disabled() != disabled) && programList[i]->canDisabled())
      {
        if(!changed)
          tree->undoStack->beginMacro("enable/disable programs");
        changed = true;
        programList[i]->setDisabled(disabled);
      }
    }
    if(changed)
      tree->undoStack->endMacro();
    if(!tree->fileSave())
      return false;

    settings.setValue("execute/useLogFile",   ui->checkBoxLogFile->isChecked());
    settings.setValue("execute/logFile",      ui->editorLogfile->text());
    settings.setValue("execute/commandIndex", ui->comboBoxCommand->currentIndex());
    return true;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ExecuteDialog::clickedStdBox(QAbstractButton *button)
{
  try
  {
    switch(ui->stdButtonBox->standardButton(button))
    {
      case QDialogButtonBox::Ok:
        if(clickedApply()) // not saved: do not run
          accept();
        break;
      case QDialogButtonBox::Apply:
        clickedApply();
        break;
      case QDialogButtonBox::Cancel:
        reject();
        break;
      default:
        qWarning("Unknown button clicked");
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void ExecuteDialog::done(int result)
{
  settings.setValue("executeDialog/geometry",    saveGeometry());
  settings.setValue("executeDialog/columnWidth", ui->tableWidget->columnWidth(0));
  QDialog::done(result);
}

/***********************************************/

void ExecuteDialog::addChildren(QTreeWidgetItem *parentItem, TreeElementComplex *parentElement)
{
  try
  {
    for(auto &element : parentElement->children())
      if(dynamic_cast<TreeElementProgram*>(element))
      {
        QTreeWidgetItem *item = new QTreeWidgetItem();
        item->setFlags(Qt::ItemIsEnabled | Qt::ItemIsSelectable | Qt::ItemIsUserCheckable);
        item->setIcon(0, QIcon(":/icons/scalable/program.svg"));
        item->setText(0, element->selectedValue());
        item->setText(1, element->comment());
        item->setCheckState(0, (element->disabled()) ? Qt::Unchecked : Qt::Checked);
        itemList.push_back(item);
        programList.push_back(element);
        parentItem->addChild(item);

        // recursively add children
        addChildren(item, dynamic_cast<TreeElementComplex*>(element));
      }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
