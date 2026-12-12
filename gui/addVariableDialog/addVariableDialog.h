/***********************************************/
/**
* @file addVariableDialog.h
*
* @brief Dialog to add variables.
*
* @author Sebastian Strasser
* @date 2016-10-17
*/
/***********************************************/

#ifndef __GROOPSGUI__ADDVARIABLEDIALOG__
#define __GROOPSGUI__ADDVARIABLEDIALOG__

#include <QDialog>

/***** TYPES ***********************************/

namespace Ui
{
  class AddVariableDialog;
}

class Tree;
class TreeElement;
class TreeElementGlobal;

/***** CLASS ***********************************/

class AddVariableDialog : public QDialog
{
  Q_OBJECT

  std::unique_ptr<Ui::AddVariableDialog> ui;
  QString sourceType;
  bool    disableCreateLink;

public:
  AddVariableDialog(Tree *tree, const QString &type, const QString &label, bool disablePlace, bool disableCreateLink, QWidget *parent=nullptr);
 ~AddVariableDialog();

  QString type()     const;
  QString label()    const;
  bool    inGlobal() const;
  bool    setLink()  const;

private slots:
  void nameEdited(const QString &label);
  void typeChanged(int index);
};

/***********************************************/

#endif
