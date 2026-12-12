/***********************************************/
/**
* @file settingsPathDialog.h
*
* @brief Dialog to set up default paths and files.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-10-13
*/
/***********************************************/

#ifndef __GROOPSGUI__SETTINGSPATHDIALOG__
#define __GROOPSGUI__SETTINGSPATHDIALOG__

#include <QDialog>
#include <QSettings>
#include "base/importGroops.h"

/***** TYPES ***********************************/

namespace Ui
{
  class SettingsPathDialog;
}

/***** CLASS ***********************************/

class SettingsPathDialog : public QDialog
{
  Q_OBJECT

  std::unique_ptr<Ui::SettingsPathDialog> ui;
  QSettings settings;

public:
  SettingsPathDialog(QWidget *parent=nullptr);
 ~SettingsPathDialog();

  bool isSchemaValid(const QString filename);

  /** @brief Saves size and position of the window, called by accept() and reject(). */
  void done(int result) override;

public slots:
  void clickedSchemaFile();
  void clickedTemplateFile();
  void clickedWorkingDir();
  void clickedDocumentationDir();
  void clickedOk();
};

/***********************************************/

#endif
