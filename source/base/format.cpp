/***********************************************/
/**
* @file format.cpp
*
* @brief Format of numbers.
*
* @author Torsten Mayer-Guerr
* @author Sebastian Strasser
* @date 2016-07-15
*
*/
/***********************************************/

#include "base/importStd.h"
#include "base/time.h"
#include "base/format.h"
#include <regex>
#include <charconv>

/***** FUNCTIONS *******************************/

std::string operator%(LongDouble value, std::string_view format)
{
  try
  {
    UInt   year=0, month=0, day=0, hour=0, min=0;
    Double sec=0;
    Bool   hasDateTime = FALSE;

    std::string result;
    for(std::string_view::size_type pos=0; pos<format.size();)
    {
      auto posOld = pos;
      pos = format.find('%', posOld);
      result.append(format, posOld, pos - posOld);
      if(pos == std::string_view::npos)
        break;
      pos++;

      // parse %[flags][width][.precision]specifier format
      std::stringstream ss;
      auto c = format.at(pos++);

      // [flags]
      Bool hasSubSpecifiers = FALSE;
      for(;;)
      {
        if     (c=='0') ss.fill('0');
        else if(c==' ') ss.fill(' ');
        else if(c=='-') ss.setf(std::ios_base::left, std::ios_base::adjustfield);
        else if(c=='#') throw(Exception("'#' not supported"));
        else if(c=='+') throw(Exception("'+' not supported"));
        else break;
        c = format.at(pos++);
        hasSubSpecifiers = TRUE;
      }

      // [width]
      if(std::isdigit(static_cast<unsigned char>(c)))
      {
        UInt width = 0;
        auto [ptr, ec] = std::from_chars(format.data()+pos-1, format.data()+format.size(), width);
        ss.width(width);
        pos = ptr-format.data();
        c = format.at(pos++);
        hasSubSpecifiers = TRUE;
      }

      // [.precision]
      if(c == '.')
      {
        UInt precision = 0;
        auto [ptr, ec] = std::from_chars(format.data()+pos, format.data()+format.size(), precision);
        ss.precision(precision);
        pos = ptr-format.data();
        c = format.at(pos++);
        hasSubSpecifiers = TRUE;
      }

      // specifier
      switch(c)
      {
        case '%': ss<<'%'; break;
        case 'c': ss<<static_cast<char>(std::round(value)); break;
        case 'i': ss<<static_cast<long int>(std::round(value)); break;
        case 'f': ss.setf(std::ios::fixed,      std::ios::floatfield); ss<<value; break;
        case 'e': ss.setf(std::ios::scientific, std::ios::floatfield); ss<<value; break;
        case 'g': ss<<value; break;
        case 'O': ss<<mjd2time(value).dayOfYear(); break;
        case 'W': ss<<(static_cast<int>(std::floor(value))-44244)/7; break; // GPS week
        case 'w': ss<<(static_cast<int>(std::floor(value))-44244)%7; break; // GPS day of week
        // date/time preparation
        case 'y': case 'm': case 'd':
        case 'H': case 'M': case 'S':
        case 'D': case 'T': case 'Y':
        {
          if(!hasDateTime)
          {
            mjd2time(value).date(year, month, day, hour, min, sec);
            hasDateTime = TRUE;

            // check (once) if complete format string contains %S with precision (e.g. %.2S),
            // find maximum precision of any %S, and round time accordingly
            if(format.find('S') != std::string_view::npos)
            {
              Int secondPrecision = 0;
              static const std::regex regexPattern(R"(%[\d #+\-]*\.(\d+)S)");
              for(std::cregex_iterator iter(format.data(), format.data()+format.size(), regexPattern), end; iter!=end; ++iter)
                secondPrecision = std::max(std::stoi((*iter)[1].str()), secondPrecision);
              // round seconds to precision considering rollovers
              if(secondPrecision)
              {
                sec = std::round(sec*std::pow(10., secondPrecision))/std::pow(10., secondPrecision) + std::pow(10., -(secondPrecision+1));
                date2time(year, month, day, hour, min, sec).date(year, month, day, hour, min, sec);
              }
            }
          }

          switch(c)
          {
            case 'y': ss<<std::setw(4)<<std::setfill('0')<<year;     break;
            case 'Y': ss<<std::setw(2)<<std::setfill('0')<<year%100; break;  // two digit year
            case 'm': ss<<std::setw(2)<<std::setfill('0')<<month;    break;
            case 'd': ss<<std::setw(2)<<std::setfill('0')<<day;      break;
            case 'H': ss<<std::setw(2)<<std::setfill('0')<<hour;     break;
            case 'M': ss<<std::setw(2)<<std::setfill('0')<<min;      break;
            case 'D': ss<<std::setw(4)<<std::setfill('0')<<year<<'-'<<std::setw(2)<<std::setfill('0')<<month<<'-'<<std::setw(2)<<std::setfill('0')<<day; break;
            case 'T': ss<<std::setw(2)<<std::setfill('0')<<hour<<'-'<<std::setw(2)<<std::setfill('0')<<min<<'-'<<std::setw(2)<<std::setfill('0')<<std::lround(sec); break;
            case 'S':
            {
              if(hasSubSpecifiers)
                {ss.setf(std::ios::fixed, std::ios::floatfield); ss<<sec;}
              else
                ss<<std::setw(2)<<std::setfill('0')<<std::lround(sec);
              break;
            }
          }
          break;
        }
        default:
          throw Exception("unknown formatter '%"s+c+"'");
      }
      result += ss.str();
    }
    return result;
  }
  catch(std::exception &e)
  {
    GROOPS_RETHROW(e)
  }
}

/*************************************************/

std::string operator%(const Time &x, std::string_view format)
{
  LongDouble value = x.mjdMod();
  value += x.mjdInt();
  return value%format;
}

/*************************************************/
