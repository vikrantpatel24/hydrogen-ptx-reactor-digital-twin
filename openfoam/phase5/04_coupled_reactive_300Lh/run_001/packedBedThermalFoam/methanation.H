#ifndef PTX_METHANATION_H
#define PTX_METHANATION_H

#include <cmath>
#include <algorithm>

// Phase 5, H2-rich single-reaction benchmark. All quantities are SI.
// Gas density is fixed in the transport operators. Kinetics use the local
// mole fractions and temperature at a fixed absolute pressure of 1 bar.
namespace methanation
{
    constexpr double R = 8.31446;
    constexpr double rho = 0.08850659;
    constexpr double cp = 8380.0;
    constexpr double kEff = 0.27;
    constexpr double rhoCatBulk = 650.0;
    constexpr double hRelease = 165000.0;  // minus reaction enthalpy, J/mol
    constexpr double M1 = 0.044009, M2 = 0.002016;
    constexpr double M3 = 0.016043, M4 = 0.018015;
    constexpr double Yin = 0.03*M1/(0.03*M1+0.97*M2);
    constexpr double floorC = 1e-6;       // mol/m3

    struct Coefficients
    {
        double sink, reverse;             // net CO2 mass-fraction loss = sink*Y - reverse
    };

    inline Coefficients evaluate(const double y, const double temperature)
    {
        // Only trial-state evaluation is bounded. The solution itself is never clipped.
        const double co2 = std::min(Yin, std::max(y,0.0));
        const double extent = (Yin - co2)/M1;
        const double h2   = (1-Yin) - 4*M2*extent;
        const double ch4  = M3*extent;
        const double h2o  = 2*M4*extent;
        const double molPerKg = co2/M1 + h2/M2 + ch4/M3 + h2o/M4;
        const double cTot = 100000.0/(R*temperature);
        const double scale = cTot/molPerKg;
        const double cPerY = scale/M1;
        const double cH2 = std::max(scale*h2/M2, floorC);
        const double cCH4 = scale*ch4/M3;
        const double cH2O = scale*h2o/M4;
        const double k = 6.76e5*std::exp(-83900.0/(R*temperature));
        const double Kp = std::exp(123.2-19.353*std::log(temperature-273.15));
        const double Kc = Kp/(cTot*cTot);  // P and reference pressure both 1 bar
        const double eq = cCH4*cH2O*cH2O/(Kc*std::pow(cH2,4.0));
        const double a = rhoCatBulk*M1/rho*k*std::pow(cH2,0.2)
            /std::pow(std::max(co2*cPerY,floorC),0.7);
        return {a*cPerY,a*eq};
    }
}
#endif
