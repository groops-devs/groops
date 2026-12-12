/***********************************************/
/**
* @file treeElementFileName.cpp
*
* @brief Element with file selector.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2006-06-10
*/
/***********************************************/

#include <QtDebug>
#include <QHBoxLayout>
#include <QPushButton>
#include <QFileDialog>
#include "base/importGroops.h"
#include "tree/tree.h"
#include "tree/treeElement.h"
#include "tree/treeElementComplex.h"
#include "tree/treeElementFileName.h"

/***********************************************/

TreeElementFileName::TreeElementFileName(Tree *tree, TreeElementComplex *parentElement, XsdElementPtr xsdElement,
                                         const QString &defaultOverride, XmlNodePtr xmlNode, bool fillWithDefaults)
  : TreeElementSimple(tree, parentElement, xsdElement, defaultOverride, xmlNode, fillWithDefaults)
{
}

/***********************************************/

QWidget *TreeElementFileName::createEditor()
{
  try
  {
    // create layout
    QWidget *layoutWidget = new QWidget(tree);
    QHBoxLayout *layout   = new QHBoxLayout(layoutWidget);
    layout->setContentsMargins(0, 0, 0, 0);

    // create ComboBox
    QComboBox *comboBox = createComboBox(true);
    layout->addWidget(comboBox);
    layoutWidget->setFocusProxy(comboBox);

    // create FileSelector Button
    openFileButton = new QPushButton(layoutWidget);
    openFileButton->setIcon(QIcon(":/icons/scalable/document-open.svg"));
    openFileButton->setToolTip(tr("Select file (Ctrl+Space)"));
    layout->addWidget(openFileButton);
    // signals and slots connections
    connect(openFileButton, &QPushButton::clicked, this, &TreeElementFileName::openFileClicked);

    return layoutWidget;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/

void TreeElementFileName::openFileClicked()
{
  try
  {
    // if directory doesn't exist, repeatedly go up one directory until it exists
    QFileInfo startFile(tree->addWorkingDirectory(selectedResult()));
    while(!startFile.isFile() && !startFile.absoluteDir().exists() && !startFile.absoluteDir().isRoot())
    {
      QString dir = startFile.absolutePath();
      dir.truncate(dir.lastIndexOf("/")+1);
      startFile = QFileInfo(dir + startFile.fileName());
    }

    // lambda to replace beginning part of path with global variable (longest match of complete directory or file names)
    auto replaceByVariable = [&](const QString &path)
    {
      const QString pathNormalized = QDir::fromNativeSeparators(path);
      QString variable, parsedVariable;
      for(int i=_valueCount; i<_valueList.size(); i++) // all possible links
      {
        const QString parsed = QDir::fromNativeSeparators(parseExpression("{"+_valueList.at(i)+"}", variables.varList));
        if(parsed.isEmpty() || (parsed.size() <= parsedVariable.size()) || !pathNormalized.startsWith(parsed))
          continue;
        if(!parsed.endsWith('/') && (pathNormalized.size() > parsed.size()) && (pathNormalized.at(parsed.size()) != '/')) // e.g. "/data/orb" does not match "/data/orbit/x"
          continue;
        variable       = "{"+_valueList.at(i)+"}";
        parsedVariable = parsed;
      }
      return variable+path.mid(parsedVariable.size());
    };

    // possible to add several elements?
    if(unbounded())
    {
      QStringList files = QFileDialog::getOpenFileNames(openFileButton, name(), startFile.absoluteFilePath());
      if(files.size()==0)
        return;

      const bool isMacro = (files.size() > 1); // one undo step for all files
      if(isMacro)
        tree->undoStack->beginMacro("change "+name());
      for(int i=0; i<files.size()-1; i++)
      {
        XmlNodePtr xmlNode = createXmlTree(true);
        if(!xmlNode || !parentElement)
          continue;
        xmlNode->setText(replaceByVariable(tree->stripWorkingDirectory(files[i])));
        parentElement->addChild(this, type(), "", xmlNode);
      }
      changeSelectedValue(replaceByVariable(tree->stripWorkingDirectory(files.last())));
      if(isMacro)
        tree->undoStack->endMacro();
    }
    else
    {
      // File Selector Dialog
      QString selectedPath = QFileDialog::getSaveFileName(openFileButton, name(), startFile.absoluteFilePath(), "", nullptr, QFileDialog::DontConfirmOverwrite);
      if(!selectedPath.isEmpty())
        changeSelectedValue(replaceByVariable(tree->stripWorkingDirectory(selectedPath)));
    }
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e);
  }
}

/***********************************************/
