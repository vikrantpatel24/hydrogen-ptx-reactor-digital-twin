#include "fvCFD.H"
#include <cmath>

int main(int argc, char *argv[])
{
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    volScalarField YCO2
    (
        IOobject
        (
            "YCO2",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    volVectorField U
    (
        IOobject
        (
            "U",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    surfaceScalarField phi
    (
        IOobject
        (
            "phi",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    IOdictionary transportProperties
    (
        IOobject
        (
            "transportProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    dimensionedScalar DT
    (
        "DT",
        dimViscosity,
        transportProperties
    );

    // Reactor operating conditions
    const scalar R = 8.31446;
    const scalar temperature = 445.15;
    const scalar pressure = 100000.0;

    const scalar rhoGas = 0.08850659;
    const scalar rhoCatBulk = 650.0;

    // Molar masses [kg/mol]
    const scalar MCO2 = 0.044009;
    const scalar MH2  = 0.002016;
    const scalar MCH4 = 0.016043;
    const scalar MH2O = 0.018015;

    const scalar Mmix = 0.03*MCO2 + 0.97*MH2;
    const scalar YinCO2 = 0.03*MCO2/Mmix;
    const scalar YinH2 = 1.0 - YinCO2;

    // Kinetic parameters from the Python model
    const scalar k0 = 6.76e5;
    const scalar EA = 8.39e4;
    const scalar Cfloor = 1e-6;

    const scalar k =
        k0*std::exp(-EA/(R*temperature));

    const scalar Kp =
        std::exp
        (
            123.2
            - 19.353*std::log(temperature - 273.15)
        );

    const scalar Kc =
        Kp*std::pow
        (
            100000.0/(R*temperature),
            -2.0
        );

    const scalar Ctotal = pressure/(R*temperature);

    // Implicit reaction sink coefficient [1/s]
    volScalarField sinkCoeff
    (
        IOobject
        (
            "sinkCoeff",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless/dimTime, 0)
    );

    // Reverse reaction contribution [1/s]
    volScalarField sourceCoeff
    (
        IOobject
        (
            "sourceCoeff",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless/dimTime, 0)
    );

    Info << "Starting isothermal reactive transport" << endl;

    while (runTime.run())
    {
        ++runTime;

        forAll(YCO2, celli)
        {
            // Guard kinetic trial-state evaluation only
            const scalar yc =
                Foam::min
                (
                    Foam::max(YCO2[celli], scalar(0)),
                    YinCO2
                );

            const scalar consumed = YinCO2 - yc;

            const scalar yh =
                YinH2 - 4.0*MH2/MCO2*consumed;

            const scalar ym = MCH4/MCO2*consumed;

            const scalar yw = 2.0*MH2O/MCO2*consumed;

            // Convert mass fractions to gas concentrations
            const scalar denominator =
                yc/MCO2 + yh/MH2 + ym/MCH4 + yw/MH2O;

            const scalar factor =
                Ctotal/(MCO2*denominator);

            const scalar CCO2 = factor*yc;

            const scalar CH2 = Foam::max
            (
                Ctotal*(yh/MH2)/denominator,
                Cfloor
            );

            const scalar CCH4 =
                Ctotal*(ym/MCH4)/denominator;

            const scalar CH2O =
                Ctotal*(yw/MH2O)/denominator;

            const scalar Ceq =
                CCH4*CH2O*CH2O
                /(Kc*std::pow(CH2, 4.0));

            const scalar coefficient =
                rhoCatBulk*MCO2/rhoGas
                *k*std::pow(CH2, 0.2)
                /std::pow
                (
                    Foam::max(CCO2, Cfloor),
                    0.7
                );

            sinkCoeff[celli] = coefficient*factor;

            sourceCoeff[celli] = coefficient*Ceq;
        }

        fvScalarMatrix YEqn
        (
            fvm::ddt(YCO2)
          + fvm::div(phi, YCO2)
          - fvm::laplacian(DT, YCO2)
          + fvm::Sp(sinkCoeff, YCO2)
         ==
            sourceCoeff
        );

        YEqn.solve();

        Info << "Time = " << runTime.timeName()
             << "  min(YCO2) = "
             << gMin(YCO2.primitiveField())
             << "  max(YCO2) = "
             << gMax(YCO2.primitiveField())
             << endl;

        runTime.write();
    }

    Info << "End" << endl;

    return 0;
}
