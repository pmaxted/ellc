1.9.2 (2026-12-25)
~~~~~~~~~~~~~~~~~~~
- Fix issue #36 "rv: n_int > 1 with flux_weighted=False raises IndexError"

1.9.1 (2026-11-12)
~~~~~~~~~~~~~~~~~~~
- Fix issue #31 "Flux-weighted RV spot term is too large"

1.9.0 (2026-11-07)
~~~~~~~~~~~~~~~~~~~
- Migrate to meson.build for installation.

1.8.15 (2026-09-24)
~~~~~~~~~~~~~~~~~~~
 - Fix n_int > 1 returns unsmeared flux at t - t_exp/2 (lc, fluxes, rv)
   (#23)

1.8.11 (2026-06-22)
~~~~~~~~~~~~~~~~~~~
 - reduce initial search range for brent on line 1608 of stellar.f90 to avoid
   bug where wrong theta value is found for some (extreme) cases.

1.8.11 (2024-11-16)
~~~~~~~~~~~~~~~~~~~
 - CHANGELOG.rst entries now with most recent changes at the top.
 - In rv.py, ensure n_mugrid_1, mugrid_1, n_mugrid_2, mugrid_2 are set if 
   flux_weighted=False
 - In J0113+31.py, use verbose=0, add usecols for reading some data files, and
   change samples = sampler.chain[:, nruns//2:, :].reshape((-1, ndim)), and
   skip error on calculation of autocorrelation length
 - Added scipy, emcee, corner and matplotlib to requirements in setup.py
 - Changed url in setup.py to github page.
 - Added printing of spot parameters if verbose >= v_user
 - Fixed bug with shape of spots_1 and spots_2 arrays in ellc.f90 and used
   order='F' to create of spot parameter arrays in lc.py, rv.py, fluxes.py

1.8.10 (2024-11-16)
~~~~~~~~~~~~~~~~~~~
 - Pull request #16 "Update ellc for compatibility with Python 3.12" 
   
1.8.9 (2024-04-16)
~~~~~~~~~~~~~~~~~~
 - fix to bug in starshape for some compilers due to floating point initialisation of a variable. 

1.8.8 (2023-05-22)
~~~~~~~~~~~~~~~~~~
 - correction to inline docs for definition of domdot

1.8.7 (2022-11-04)
~~~~~~~~~~~~~~~~~~
 - catch and fix cases of wrong root returned in roche_l1

1.8.6 (2021-01-13)
~~~~~~~~~~~~~~~~~~
 - added exit-with-best-guess to brent for cases where convergence fails

1.8.5 (2019-08-08)
~~~~~~~~~~~~~~~~~~
 - added installation hint for mac users
 
1.8.4 (2019-05-17)
~~~~~~~~~~~~~~~~~~
 - output from fluxes() now normalized consistently with output from lc() 
 
1.8.3 (2019-05-16)
~~~~~~~~~~~~~~~~~~
 - fixed bugs in fluxes.py
 
1.8.2 (2018-12-19)
~~~~~~~~~~~~~~~~~~
 - improved reliability of bright() function for the case exact_grav=True
 - fix for case of exactly overlapping circles.
 
1.8.1 (2018-08-24)
~~~~~~~~~~~~~~~~~~
 - Fixed bug in lc() that caused a crash NaN appears in the array of
   calculated fluxes and verbose=True
 - Removed "external" declrations in gauss_legendre.f90.
 - Fixed indentation error in fluxes.py
 
1.8.0 (2018-02-21)
~~~~~~~~~~~~~~~~~~
 - Made bright() routine more robust for the case radius_1 = radius_2
 - Added iteration limits to while loops in starshape()
 - Added elegent exit from failed calculation of integration limits.
 - Added tolerance to minimum area for numerical integration to avoid 
   numerical errors for near-tangent ellipse intersections.
 - Caught error in ell_ell_overlap due to four very close near-tangent points
 - Made subroutine bright() more robust when working near the limb.
 - Changed default grid size to "default" in rv() and fluxes()

1.7.1 (2017-12-01)
~~~~~~~~~~~~~~~~~~
 - Fixed bug in calling of ellc.rv with flux_weighted=True

1.7.0 (2017-12-01)
~~~~~~~~~~~~~~~~~~
 - Added "love" model for star shape from Correia et al.,  2014A&A...570L...5C

1.6.3 (2017-11-16)
~~~~~~~~~~~~~~~~~~
 - Added "power-2" limb darkening law
 - Added tolerance within which to set mu values > 1 to mu=1 in stellar.f90 
 - Fixed problems with MANIFEST.in

1.6.1 (2017-05-05)
~~~~~~~~~~~~~~~~~~
 - Bug fix for total eclipses with spots introduced in previous version.
 - Added note to in-line documentation regarding simplified reflection and
   geometric albedo.

1.6.0 (2017-05-05)
~~~~~~~~~~~~~~~~~~
 - Added "mugrid" limb darkening law.
 - Updated factor for converting K and P to a.sini to be consistent with nominal
   solar constants from IAU Resolution B3.
   (https://www.iau.org/static/resolutions/IAU2015_English.pdf)
 - Changed polynomial root polishing algorithm in ell_ell_roots to Maehly's
   procedure.
 - Fixed bug with eclipses of spots on the limb (iiswitch values swapped).
 - Updated machine constants to double precision in solve_real_poly.f90 
 - Limit correction for eclipsed spots to less than eclipsed flux.

1.5.3 (2016-11-21)
~~~~~~~~~~~~~~~~~~
 Tidy up output of ldy.list_bands() - fixes crash in ellc_emcee
 Made use of priors in ellc_emcee python3 safe.
 Added "import setuptools" to setup.py

1.5.2 (2016-11-21)
~~~~~~~~~~~~~~~~~~
 Added ugriz bands to ldy

1.5.0 (2016-09-26)
~~~~~~~~~~~~~~~~~~
 Revised coordinate systems used internally.  This is needed for a consistent
 fix to a bug in RM effect in 1.4.3 and a bug in the flux-weighted radial
 velocity when using detailed reflection.

 Added module coords.f90

 Added GD448_rv.py to examples/GD448 to test RV+heating calculations.

 Added notes/figures on coordinate systems in subdirectory doc/.

 Fixed bug initialisation of vsini_2 value in lc.py and rv.py. This changes
 the output of examples/PhotRM/PhotRM.py

 Improved calculation of gravity in the exact_grav case - now done on the
 Roche equipotential at the same angular coordinate as the ellipsoid surface.

 Added option to use an improved calculation of ellipsoid size for Roche
 potential case so that volume of the Roche equipotential surface is constant
 in an eccentric orbit and is equal to the volume of a sphere with radius
 specified by the user. With the star model "roche", the volume is calculated
 either the volume of the approximating ellipsoid. For synchronous rotation
 only, the new star shape model "roche_v" uses equation (2.18) from Kopal
 "Dynamics of Close Binary Systems" (Springer, 1978) to calculate the volume
 enclosed by the equipotential surface. This makes very little difference
 unless the star is very distorted and is slower.

 Made printing of parameters python3 compatible in J0113+31.py
 Added bin/ellc_emcee

1.4.3 (2016-06-21)
~~~~~~~~~~~~~~~~~~
 Corrected bug in calculation of simplified reflection  
 Corrected bug in calculation of flux-weighted radial velocity for stars with
 detailed reflection.
 Added check for flux_weighted radial velocity combined with simplified
 reflection in rv().

1.4.2 (2016-06-09)
~~~~~~~~~~~~~~~~~~
 Avoided problems with NaNs returned in rare cases where the spot is on the
 limb but no tangent points are defined for the projected ellipse.
 Also removed stop for the case ntouch > 4.
 Corrected first line of doc string for rv() (Errors spotted by Bogumil Pilecki)
 Correct bug in ellc.rv() - calculation of rv for iobs=0 can cause crash

1.4.1 (2016-06-04)
~~~~~~~~~~~~~~~~~~
 Avoided stop in ell_ell_intersect when ellipse intersection algorithm fails.

1.4.0 (2016-05-24)
~~~~~~~~~~~~~~~~~~
 Added speed-up to ellc.rv() for flux_weight=False.
 Corrected bug in initialisation of star shapes/fluxes for eccentric orbits.
 Fixed crash in lc.py for some choices of limb darkening law.

1.3.0 (2016-05-11)
~~~~~~~~~~~~~~~~~~
 Added test to catch rare case in module ellipse, subroutine ell_ell_intersect
 where test for tangent/intersection point fails because one of the mid-points 
 between the intersection/tangent points is also a tangent point (or nearly 
 so).

1.2.0 (2016-05-11)
~~~~~~~~~~~~~~~~~~
 Added clean exit if polynomial root finding step fails in ell_ell_intersect,
 and raised warning for cases where results may be inaccurate due to
 root-polishing convergence problems.

1.1.0 (2016-05-11)
~~~~~~~~~~~~~~~~~~
 Changed definition of third-light contribution to be more intuitive.

1.0.0 (2016-05-11)
~~~~~~~~~~~~~~~~~~
Version sent to A&A
