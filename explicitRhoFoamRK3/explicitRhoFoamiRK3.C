#include "fvCFD.H"

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "SSP-RK3 EMV density and momentum solver."
    );

    #include "postProcess.H"
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createFields.H"

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        const dimensionedScalar dt = runTime.deltaT();

        const dimensionedScalar dx
        (
            "dx",
            dimLength,
            1.0/gMax(mesh.deltaCoeffs().primitiveField())
        );

        const dimensionedScalar a2 =
            sqr(dx)/(3.0*sqr(dt));

        const dimensionedScalar rho0
        (
            "rho0",
            dimDensity,
            1.0
        );

        const dimensionedScalar mu = rho0*nu;

        Info<< "dx = " << dx << nl << endl;

        const volScalarField rhoN("rhoN", rho);
        const volVectorField rhoUN("rhoUN", rho*U);
        volVectorField rhoU("rhoU", rhoUN);
	
	// Runge-Kutta Method
        const scalar w[3] = {1.0, 0.25, 2.0/3.0};

        for (label s = 0; s < 3; ++s)
        {
            phi = fvc::flux(U);
            const surfaceScalarField rhoPhi
            (
                "rhoPhi", fvc::interpolate(rho)*phi
            );

            // Evaluate both right-hand sides at the same stage.
            const volScalarField divMass
            (
                "divMass", fvc::div(rhoPhi)
            );
            const volVectorField rhsMom
            (
                "rhsMom",
              - fvc::div(rhoPhi, U)
              - a2*fvc::grad(rho)
              + fvc::laplacian(mu, U)
              + (mu/3.0)*fvc::grad(fvc::div(U))
            );

            // Blend conserved density and momentum, not velocity.
            rho  = (1 - w[s])*rhoN  + w[s]*(rho  - dt*divMass);
            rhoU = (1 - w[s])*rhoUN + w[s]*(rhoU + dt*rhsMom);

            rho.correctBoundaryConditions();
            U = rhoU/rho;
            U.correctBoundaryConditions();
        }

        phi = fvc::flux(U);

        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}
