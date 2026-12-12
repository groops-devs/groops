/***********************************************/
/**
* @file main.cpp
*
* @brief Main.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2011-07-12
*/
/***********************************************/

#include <QApplication>
#include <QCommandLineParser>
#include <QFileInfo>
#include <QIcon>
#include <QMessageBox>
#include <QSettings>
#include "base/importGroops.h"
#include "base/schema.h"
#include "settingsDialog/settingsPathDialog.h"
#include "mainWindow/mainWindow.h"

/***********************************************/

class MyApplication : public QApplication
{
public:
  MyApplication(int &argc, char **argv) : QApplication(argc, argv) {}

  bool notify(QObject *receiver, QEvent *event) override;
};

/***********************************************/

bool MyApplication::notify(QObject *receiver, QEvent *event)
{
  try
  {
    return QApplication::notify(receiver, event);
  }
  catch(std::exception &e)
  {
    qWarning("%s", e.what());
    QMessageBox::critical(nullptr, "GROOPS", QString("****** Error ******\n")+e.what());
  }
  catch(...)
  {
    qWarning("Unknown ERROR");
    QMessageBox::critical(nullptr, "GROOPS", "Unknown ERROR");
  }
  return false;
}

/***********************************************/

int main(int argc, char *argv[])
{
  try
  {
    MyApplication app(argc, argv);

    QCoreApplication::setApplicationName("groopsGui");
    QCoreApplication::setOrganizationName("groops-devs");
    QGuiApplication::setDesktopFileName("groopsGui");
    QApplication::setWindowIcon(QIcon(":/icons/scalable/groops.svg"));

    QCommandLineParser parser;
    parser.setApplicationDescription("Graphical User Interface for GROOPS (Gravity Recovery Object Oriented Programming System)\n\n"
                                     "Written by: Torsten Mayer-Guerr, Wolfgang Mayer-Guerr, Sebastian Strasser\n"
                                     "GitHub repository: https://github.com/groops-devs/groops");
    parser.addHelpOption();
    parser.addOptions(
    {
      {{"c", "clean"},  "Do not open files from last session at startup."},
      {{"f", "file"},   "Open <file> at startup.", "file"},
      {{"s", "schema"}, "Set XML schema <file> at startup.", "file"}
    });
    parser.addPositionalArgument("files", "Files to open at startup.", "[files...]");
    parser.process(app); // Handle command line options

    MainWindow window;
    window.show();

    QSettings settings;
    QString fileNameSchema = settings.value("files/schemaFile").toString();

    // Set XML schema if passed as argument
    // ------------------------------------
    if(parser.isSet("schema"))
    {
      QFileInfo fileFromArg(parser.value("schema"));
      Schema schema;
      QString errorMessage;
      if(fileFromArg.isFile() && schema.readFile(fileFromArg.absoluteFilePath(), errorMessage))
      {
        fileNameSchema = fileFromArg.absoluteFilePath();
        settings.setValue("files/schemaFile", fileNameSchema);
      }
      else
        QMessageBox::critical(&window, "GROOPS", QString("File '%1' passed as argument seems not to be a valid XSD schema").arg(fileFromArg.absoluteFilePath()));
    }

    // check schema
    // ------------
    while(fileNameSchema.isEmpty() || !QFileInfo(fileNameSchema).isFile())
    {
      if(fileNameSchema.isEmpty())
        QMessageBox::information(&window, "GROOPS", "GROOPS seems not to be configured yet. You should set at least the XSD schema file.");
      else
        QMessageBox::warning(&window, "GROOPS", QString("XSD schema file '%1' not found. Please check the path settings.").arg(fileNameSchema));
      SettingsPathDialog dialog(&window);
      if(!dialog.exec())
        return 0; // without close(): the settings (e.g. the files of the last session) remain unchanged
      fileNameSchema = settings.value("files/schemaFile").toString();
    }

    // Open the files
    // --------------
    auto openFile = [&](const QString &fileName)
    {
      try
      {
        return window.fileOpen(QFileInfo(fileName).absoluteFilePath());
      }
      catch(std::exception &e)
      {
        qWarning("%s", e.what());
        QMessageBox::critical(&window, "GROOPS", QString("Cannot open file '%1':\n%2").arg(fileName, e.what()));
        return false;
      }
    };

    // ... from the previous session (from settings)
    // ---------------------------------------------
    bool isOpen = false;
    if(!parser.isSet("clean"))
      for(const auto &fileName : settings.value("openFiles").toStringList())
        if(QFileInfo::exists(fileName))
          isOpen = openFile(fileName) || isOpen;

    // ... from command line arguments
    // -------------------------------
    for(const auto &fileName : parser.values("file") + parser.positionalArguments())
      if(QFileInfo::exists(fileName))
        isOpen = openFile(fileName) || isOpen;
      else
        QMessageBox::warning(&window, "GROOPS", QString("File '%1' not found.").arg(fileName));

    if(!isOpen)
      window.fileNew();

    return app.exec();
  }
  catch(std::exception &e)
  {
    qWarning("%s", e.what());
    QMessageBox::critical(nullptr, "GROOPS", QString("****** Error ******\n")+e.what());
  }
  catch(...)
  {
    qWarning("Unknown ERROR");
    QMessageBox::critical(nullptr, "GROOPS", "Unknown ERROR");
  }

  return EXIT_FAILURE;
}

/***********************************************/
