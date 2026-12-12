/***********************************************/
/**
* @file settingsPathDialog.cpp
*
* @brief Dialog to set up default paths and files.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-13
*/
/***********************************************/

#include "ui_settingsPathDialog.h"
#include <QSettings>
#include <QFileDialog>
#include <QMessageBox>
#include <QSysInfo>
#include <QScreen>
#include "base/importGroops.h"
#include "base/schema.h"
#include "settingsPathDialog.h"

/***********************************************/

SettingsPathDialog::SettingsPathDialog(QWidget *parent) : QDialog(parent), ui(std::make_unique<Ui::SettingsPathDialog>())
{
  try
  {
    ui->setupUi(this);

    setMinimumWidth(QGuiApplication::primaryScreen()->size().width()/4);
    if(!restoreGeometry(settings.value("settingsPathDialog/geometry").toByteArray()))
      resize(minimumSizeHint()); // QDialog centers the window over its parent

    const QString baseDir(QSysInfo::productType() == "windows" ? "C:" : QDir::homePath());
    ui->editSchemaFile->setText(settings.value("files/schemaFile", QFileInfo(baseDir+"/groops/groops.xsd").absoluteFilePath()).toString());
    ui->editTemplateFile->setText(settings.value("files/templateFile").toString());
    ui->editWorkingDir->setText(settings.value("files/workingDirectory", QDir(baseDir+"/groops/scenario").absolutePath()).toString());
    ui->editDocumentationDir->setText(settings.value("files/documentationDirectory", QDir(baseDir+"/groops/docs/html").absolutePath()).toString());
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

SettingsPathDialog::~SettingsPathDialog() = default;

/***********************************************/

bool SettingsPathDialog::isSchemaValid(const QString filename)
{
  Schema schema;
  QString errorMessage;
  if(schema.readFile(filename, errorMessage))
    return true;

  QMessageBox::StandardButton button =
  QMessageBox::critical(this , tr("Choose Schema File - GROOPS"),
                        tr("File '%1' seems not to be a valid XSD schema:\n%2\nTry another file?").arg(filename, errorMessage),
                        QMessageBox::Ok | QMessageBox::Cancel);
  if(button == QMessageBox::Ok)
    clickedSchemaFile();
  return false;
}

/***********************************************/

void SettingsPathDialog::clickedSchemaFile()
{
  QString name = QFileDialog::getOpenFileName(this, tr("Choose Schema File - GROOPS"), ui->editSchemaFile->text(), tr("XML Schema files (*.xsd)"));
  if(name.isEmpty())
    return;
  if(isSchemaValid(name))
    ui->editSchemaFile->setText(name);
}

/***********************************************/

void SettingsPathDialog::clickedTemplateFile()
{
  QString name = QFileDialog::getOpenFileName(this, tr("Choose Template File - GROOPS"), ui->editTemplateFile->text(), tr("XML files (*.xml)"));
  if(!name.isEmpty())
    ui->editTemplateFile->setText(name);
}

/***********************************************/

void SettingsPathDialog::clickedWorkingDir()
{
  QString name = QFileDialog::getExistingDirectory(this, tr("Choose Working Directory - GROOPS"), ui->editWorkingDir->text());
  if(!name.isEmpty())
    ui->editWorkingDir->setText(name);
}

/***********************************************/

void SettingsPathDialog::clickedDocumentationDir()
{
  QString name = QFileDialog::getExistingDirectory(this, tr("Choose Documentation Directory - GROOPS"), ui->editDocumentationDir->text());
  if(!name.isEmpty())
    ui->editDocumentationDir->setText(name);
}


/***********************************************/

void SettingsPathDialog::clickedOk()
{
  if(!isSchemaValid(ui->editSchemaFile->text()))
    return;

  settings.setValue("files/schemaFile",             ui->editSchemaFile->text());
  settings.setValue("files/templateFile",           ui->editTemplateFile->text());
  settings.setValue("files/workingDirectory",       ui->editWorkingDir->text());
  settings.setValue("files/documentationDirectory", ui->editDocumentationDir->text());
  accept();
}

/***********************************************/

void SettingsPathDialog::done(int result)
{
  settings.setValue("settingsPathDialog/geometry", saveGeometry());
  QDialog::done(result);
}

/***********************************************/
