/***********************************************/
/**
* @file findReplaceDock.h
*
* @brief Find/replace dock.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2013-10-30
*/
/***********************************************/

#ifndef __GROOPSGUI__FINDREPLACEDOCK__
#define __GROOPSGUI__FINDREPLACEDOCK__

#include <memory>
#include <QDockWidget>
#include <QRegularExpression>

/***** TYPES ***********************************/

namespace Ui
{
  class FindReplaceDock;
}

class MainWindow;

/***** CLASS ***********************************/

class FindReplaceDock : public QDockWidget
{
  Q_OBJECT

  std::unique_ptr<Ui::FindReplaceDock> ui;
  MainWindow *mainWindow;

  void    messageNotFound();
  QRegularExpression getExpression() const;
  bool    isValidExpression(const QRegularExpression &regExp);
  void    findNext(bool forwards);

public:
  FindReplaceDock(MainWindow *parent);
 ~FindReplaceDock() override;

  void setFocusOnFind();
  void setFindText(const QString &text);
  QString getFindText() const;

public slots:
  void clickedNext();
  void clickedPrevious();
  void clickedReplace();
  void clickedReplaceAll();
  void editFindTextChanged(const QString &text);
  void searchNameChanged();
};

/***********************************************/

#endif
