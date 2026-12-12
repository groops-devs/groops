/***********************************************/
/**
* @file settingsCommandDialog.h
*
* @brief Dialog to set up commands.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-13
*/
/***********************************************/

#include "ui_settingsCommandDialog.h"
#include <QSettings>
#include <QList>
#include <QAbstractButton>
#include <QScreen>
#include "base/importGroops.h"
#include "settingsCommandDialog.h"

/***********************************************/

SettingsCommandDialog::SettingsCommandDialog(QWidget *parent) : QDialog(parent), ui(std::make_unique<Ui::SettingsCommandDialog>())
{
  try
  {
    ui->setupUi(this);

    // restore size and position of window
    // -----------------------------------
    setMinimumSize(QGuiApplication::primaryScreen()->size()/4);
    if(!restoreGeometry(settings.value("settingsCommandDialog/geometry").toByteArray()))
      resize(minimumSizeHint()); // QDialog centers the window over its parent

    // commands
    // --------
    QStringList labelList, commandList;
    readCommandList(labelList, commandList);
    int commandIndex = settings.value("execute/commandIndex", int(0)).toInt();

    // init table
    // ----------
    ui->table->setColumnCount(2);
    ui->table->setRowCount(labelList.size()+1);
    ui->table->horizontalHeader()->setStretchLastSection(true);
    ui->table->setColumnWidth(0, settings.value("settingsCommandDialog/columnWidth", int(200)).toInt());
    ui->table->setHorizontalHeaderLabels({"Label", "Command"});
    ui->table->setSelectionMode(QAbstractItemView::SingleSelection);
    ui->table->setSelectionBehavior(QAbstractItemView::SelectRows);

    for(int i=0; i<labelList.size();i++)
      insertItem(i, labelList[i], commandList[i]);
    insertItem(labelList.size(), "", "");
    ui->table->setCurrentCell(commandIndex, 1);

    connect(ui->table, &QTableWidget::cellChanged, this, &SettingsCommandDialog::tableCellChanged); // the button box is connected in the ui file
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

SettingsCommandDialog::~SettingsCommandDialog() = default;

/***********************************************/

void SettingsCommandDialog::readCommandList(QStringList &labelList, QStringList &commandList)
{
  try
  {
    QSettings settings;
    labelList    = settings.value("execute/commandLabels").toStringList();
    commandList  = settings.value("execute/commands").toStringList();
    labelList    = labelList.mid  (0, std::min(labelList.size(), commandList.size())); // settings edited by hand: keep the complete pairs
    commandList  = commandList.mid(0, std::min(labelList.size(), commandList.size()));

    if(labelList.isEmpty()) // defaults for this platform, the first one is selected
    {
#ifdef _WIN32
      labelList<<"groops";                                commandList<<R"(powershell.exe -NoExit -Command "Set-Location '%w'; groops.exe '%f'")";
      labelList<<"groopsMPI (parallel processes)";        commandList<<R"(powershell.exe -NoExit -Command "Set-Location '%w'; mpiexec /genv OMP_NUM_THREADS 1 -n %n groopsMPI.exe '%f'")";
#elif __APPLE__
      labelList<<"groops";                                commandList<<R"(osascript -e 'tell application "Terminal" to activate' -e 'tell application "Terminal" to do script "cd \"%w\" && groops \"%f\""')";
      labelList<<"groopsMPI (parallel processes)";        commandList<<R"(osascript -e 'tell application "Terminal" to activate' -e 'tell application "Terminal" to do script "cd \"%w\" && OMP_NUM_THREADS=1 mpiexec -x OMP_NUM_THREADS -n %n4 groopsMPI \"%f\""')";
#else
      labelList<<"groops (KDE)";                          commandList<<R"(konsole -e bash -ic "groops '%f'; bash")";
      labelList<<"groops (GNOME)";                        commandList<<R"(gnome-terminal -- bash -ic "groops '%f'; bash")";
      labelList<<"groopsMPI (KDE, parallel processes)";   commandList<<R"(konsole -e bash -ic "OMP_NUM_THREADS=1 mpiexec -x OMP_NUM_THREADS -n %n groopsMPI '%f'; bash")";
      labelList<<"groopsMPI (GNOME, parallel processes)"; commandList<<R"(gnome-terminal -- bash -ic "OMP_NUM_THREADS=1 mpiexec -x OMP_NUM_THREADS -n %n groopsMPI '%f'; bash")";
#endif
      settings.setValue("execute/commandLabels", labelList);
      settings.setValue("execute/commands",      commandList);
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void SettingsCommandDialog::insertItem(int row, const QString &label, const QString &command)
{
  try
  {
    QTableWidgetItem *item1 = new QTableWidgetItem(label);
    QTableWidgetItem *item2 = new QTableWidgetItem(command);
    item1->setFlags(Qt::ItemIsEnabled | Qt::ItemIsSelectable | Qt::ItemIsEditable);
    item2->setFlags(Qt::ItemIsEnabled | Qt::ItemIsSelectable | Qt::ItemIsEditable);
    ui->table->setItem(row, 0, item1);
    ui->table->setItem(row, 1, item2);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void SettingsCommandDialog::clickedUp()
{
  try
  {
    int index = ui->table->currentRow();
    if((index<1) || (index >= ui->table->rowCount()-1))
      return;

    QString label, command;
    if(ui->table->item(index, 0)) label   = ui->table->item(index, 0)->text();
    if(ui->table->item(index, 1)) command = ui->table->item(index, 1)->text();

    ui->table->removeRow(index);
    ui->table->insertRow(index-1);
    insertItem(index-1, label, command);
    ui->table->setCurrentCell(index-1, 1);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void SettingsCommandDialog::clickedDown()
{
  try
  {
    int index = ui->table->currentRow();
    if((index<0) || (index >= ui->table->rowCount()-2))
      return;

    QString label, command;
    if(ui->table->item(index, 0)) label   = ui->table->item(index, 0)->text();
    if(ui->table->item(index, 1)) command = ui->table->item(index, 1)->text();

    ui->table->removeRow(index);
    ui->table->insertRow(index+1);
    insertItem(index+1, label, command);
    ui->table->setCurrentCell(index+1, 1);
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void SettingsCommandDialog::clickedApply()
{
  try
  {
    QStringList labelList, commandList;
    for(int i=0; i<ui->table->rowCount()-1; i++)
    {
      QString label, command;
      if(ui->table->item(i, 0)) label   = ui->table->item(i, 0)->text();
      if(ui->table->item(i, 1)) command = ui->table->item(i, 1)->text();

      if((!label.isEmpty()) || (!command.isEmpty()))
      {
        labelList.append(label);
        commandList.append(command);
      }
      else
        ui->table->removeRow(i--);
    }

    settings.setValue("execute/commandLabels", labelList);
    settings.setValue("execute/commands",      commandList);
    settings.setValue("execute/commandIndex",  std::min(ui->table->currentRow(), static_cast<int>(labelList.size())-1)); // not the empty last row
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void SettingsCommandDialog::clickedStdBox(QAbstractButton *button)
{
  try
  {
    switch(ui->stdButtonBox->standardButton(button))
    {
      case QDialogButtonBox::Ok:
        clickedApply();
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

void SettingsCommandDialog::tableCellChanged(int /*row*/, int /*column*/)
{
  try
  {
    QString label, command;
    int rows  = ui->table->rowCount();
    if(ui->table->item(rows-1, 0)) label   = ui->table->item(rows-1, 0)->text();
    if(ui->table->item(rows-1, 1)) command = ui->table->item(rows-1, 1)->text();

    if((!label.isEmpty()) || (!command.isEmpty()))
    {
      ui->table->insertRow(rows);
      insertItem(rows, "", "");
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void SettingsCommandDialog::done(int result)
{
  settings.setValue("settingsCommandDialog/geometry",    saveGeometry());
  settings.setValue("settingsCommandDialog/columnWidth", ui->table->columnWidth(0));
  QDialog::done(result);
}

/***********************************************/
