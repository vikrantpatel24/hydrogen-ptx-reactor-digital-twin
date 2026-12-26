// Steady, wall-cooled 300 L/h benchmark via pseudo-time marching.
// Frozen conservative flux, common species diffusivity, reaction extent closure.
// Positive Qdot is heat generated per unit bed volume, W/m3.
#include "fvCFD.H"
#include "methanation.H"

int main(int argc, char *argv[])
{
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    volScalarField YCO2
    (
        IOobject("YCO2", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );
    volScalarField T
    (
        IOobject("T", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );
    volScalarField Qdot
    (
        IOobject("Qdot", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );
    volVectorField U
    (
        IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );
    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );
    IOdictionary transportProperties
    (
        IOobject("transportProperties", runTime.constant(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE)
    );
    const dimensionedScalar Dspecies("Dspecies", dimViscosity, transportProperties);
    const dimensionedScalar alphaEff
    (
        "alphaEff", dimViscosity,
        methanation::kEff/(methanation::rho*methanation::cp)
    );
    const dimensionedScalar rhoCp
    (
        "rhoCp", dimensionSet(1,-1,-2,-1,0,0,0),
        methanation::rho*methanation::cp
    );
    volScalarField aLoss
    (
        IOobject("aLoss", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh, dimensionedScalar("zero", dimless/dimTime, 0)
    );
    volScalarField bReverse
    (
        IOobject("bReverse", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh, dimensionedScalar("zero", dimless/dimTime, 0)
    );

    Info << "Coupled CO2 and heat transport with frozen phi" << nl
         << "Dspecies = " << Dspecies << " alphaEff = " << alphaEff << endl;
    while (runTime.run())
    {
        ++runTime;
        // The latest T and composition update the nonlinear coefficients.
        forAll(YCO2, i)
        {
            if (!std::isfinite(T[i]) || T[i]<423.15 || T[i]>873.15
                || !std::isfinite(YCO2[i]) || YCO2[i]<-1e-8
                || YCO2[i]>methanation::Yin+1e-8)
            {
                FatalErrorInFunction << "Out of range at cell " << i
                    << ": YCO2=" << YCO2[i] << ", T=" << T[i] << exit(FatalError);
            }
            const auto coefficients = methanation::evaluate(YCO2[i],T[i]);
            aLoss[i] = coefficients.sink;
            bReverse[i] = coefficients.reverse;
        }
        fvScalarMatrix YEqn
        (
            fvm::ddt(YCO2) + fvm::div(phi,YCO2)
          - fvm::laplacian(Dspecies,YCO2) + fvm::Sp(aLoss,YCO2)
         == bReverse
        );
        YEqn.solve();

        // The heat equation uses the SAME net sink as the just-solved
        // species equation, including the implicit forward contribution.
        forAll(Qdot, i)
        {
            const scalar loss = aLoss[i]*YCO2[i] - bReverse[i];
            Qdot[i] = methanation::rho*methanation::hRelease/methanation::M1*loss;
        }
        Qdot.correctBoundaryConditions();
        fvScalarMatrix TEqn
        (
            fvm::ddt(T) + fvm::div(phi,T) - fvm::laplacian(alphaEff,T)
         == Qdot/rhoCp
        );
        TEqn.solve();

        Info << "Pseudo-time " << runTime.timeName()
             << "  min(YCO2) " << gMin(YCO2.primitiveField())
             << "  Tmax [K] " << gMax(T.primitiveField()) << endl;
        runTime.write();
    }
    Info << "End" << endl;
    return 0;
}
