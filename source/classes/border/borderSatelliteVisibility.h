/***********************************************/
/**
* @file borderSatelliteVisibility.h
*
* @brief Satellite visibility border.
* @see Border
*
* @author Andreas Kvas
* @date 2026-09-18
*
*/
/***********************************************/

#ifndef __GROOPS_BORDERSATELLITEVISIBILITY__
#define __GROOPS_BORDERSATELLITEVISIBILITY__

// Latex documentation
#ifdef DOCSTRING_Border
static const char *docstringBorderSatelliteVisibility = R"(
\subsection{SatelliteVisibility}
Selects skyplot directions for an antenna at a given geographic \config{stationLatitude}
at Earth surface that can geometrically reach a circular satellite orbit at \config{orbitHeight}
above the Earth's surface and given \config{inclination}. The resulting boundary defines
the long-term geometrical visibility envelope.  In this context longitude is interpreted
as azimuth, measured clockwise from north, and latitude as elevation.

\begin{itemize}
  \item GPS:     \config{orbitHeight}=\verb|20.200e3|, \config{inclination}=\verb|55|
  \item Galileo: \config{orbitHeight}=\verb|23.222e3|, \config{inclination}=\verb|56|
  \item GLONASS: \config{orbitHeight}=\verb|19.140e3|, \config{inclination}=\verb|64.8|
  \item BeiDou:  \config{orbitHeight}=\verb|21.528e3|, \config{inclination}=\verb|55|
\end{itemize}

\fig{!hb}{0.4}{skyplot_2026-03-30.graz}{fig:borderSatelliteVisibility}{Skyplot of Graz 2026-03-30 (latitude=$47.07^\circ$), GPS: red, Beidou: orange, Galileo: blue, GLONASS: green, gray area: no-visibility for GLONASS.}
)";
#endif

/***********************************************/

#include "base/import.h"
#include "config/config.h"
#include "classes/border/border.h"

/***** CLASS ***********************************/

/** @brief Satellite visibility border.
* @ingroup borderGroup
* @see Border */
class BorderSatelliteVisibility : public BorderBase
{
  Angle       minElevation, inclination;
  Double      rSat;
  Vector3d    posStation;
  Transform3d local2global;
  Bool        exclude;

public:
  BorderSatelliteVisibility(Config &config);

  Bool isInnerPoint(Angle azimuth, Angle elevation) const override;
  Bool isExclude() const override {return exclude;}
};

/***********************************************/

inline BorderSatelliteVisibility::BorderSatelliteVisibility(Config &config)
{
  Angle  latitude;
  Double a, f;

  readConfig(config, "orbitHeight",       rSat,         Config::MUSTSET, "20200e3", "[m] satellite's orbit alitutde");
  readConfig(config, "inclination",       inclination,  Config::MUSTSET, "55",      "[deg] inclination of the satellite orbit");
  readConfig(config, "elevationCutOff",   minElevation, Config::DEFAULT, "5",       "[deg] minimum elevation angle for satellite visibility");
  readConfig(config, "stationLatitude",   latitude,     Config::MUSTSET, "",        "[deg] geographic latitude of the station");
  readConfig(config, "R",                 a,            Config::DEFAULT,  STRING_DEFAULT_GRS80_a, "[m] major axsis of the ellipsoid/sphere");
  readConfig(config, "inverseFlattening", f,            Config::DEFAULT,  STRING_DEFAULT_GRS80_f, "flattening of the ellipsoid, 0: sphere");
  readConfig(config, "exclude",           exclude,      Config::DEFAULT, "0",       "dismiss points inside");
  if(isCreateSchema(config)) return;

  rSat += DEFAULT_R;
  Ellipsoid ellipsoid(a,f);
  posStation   = ellipsoid(Angle(0), latitude, 0.);
  local2global = localNorthEastUp(posStation, ellipsoid);
}

/***********************************************/

inline Bool BorderSatelliteVisibility::isInnerPoint(Angle azimuth, Angle elevation) const
{
  if((elevation < minElevation) || (elevation > Angle(PI/2.)))
    return FALSE;

  const Vector3d k  = local2global.transform(polar(azimuth, elevation, 1.));
  const Double   rk = inner(posStation, k);
  return std::fabs((posStation+(std::sqrt(rk*rk+rSat*rSat-posStation.quadsum())-rk)*k).phi()) <= std::fabs(inclination);
}

/***********************************************/

#endif /* __GROOPS_BORDERSATELLITEVISIBILITY__ */
