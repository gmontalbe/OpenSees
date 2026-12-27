.. _saws-material-notes:

``SAWSMaterial``: known problems (notes for future changes)
===========================================================

These are working notes, not a command reference. They were written on
2026-12-07, while running cmv2 collapse analyses (timber frames with
``BoltGroupSection2d`` joints whose fasteners use ``SAWS`` through
``HankinsonSection2d``). Nothing here has been changed in the code yet.

Source: ``SRC/material/uniaxial/SAWSMaterial.cpp``.

1. Trial excursions past the failure slip
-----------------------------------------

``setTrialStrain`` restores the committed history (``LPATH = cLPATH``, ...)
and then calls the hysteresis routine. That routine checks
(``SAWSMaterial.cpp`` around line 197):

.. code-block:: cpp

   if ( fabs(DISPL) >= DF || LPATH == 0) {
     FORCE = 1.0e-8*DISPL;
     STIFF = 1.0e-8;
     LPATH = 0 ;
     opserr << "Strain too large" << endln;
     return 0;
   }

Inside a Newton iteration a *trial* slip can overshoot far beyond the
committed state. As soon as one iterate passes ``DF``, the fastener returns
zero force and practically zero stiffness for that iterate. The iteration
is then evaluated on a structure that has lost the fastener, even though the
converged (committed) state would be nowhere near failure. Newton often fails
from there, and the analysis falls back to sub-steps or other algorithms.

The state is not corrupted: the next ``setTrialStrain`` restores the committed
``LPATH``, so a rejected iterate does not kill the fastener permanently. The
cost is convergence.

Observed in cmv2 (``frame_irregular`` example, scenario ``successive``:
two columns removed 0.2 s apart; Newmark, ``dt = 0.002``, ``NormDispIncr``
1e-4):

* "Strain too large" was printed 138,186 times in one run.
* The largest *committed* fastener slip was about 9.6 mm (0.48 of the 20 mm
  slip limit used there). For the parameters below, ``DF`` is about 84.5 mm.
  So every message came from rejected trial iterates.
* The same model with a different member mesh (nseg 2/4 instead of 3/5)
  printed nothing and needed 12 instead of 17 sub-stepped time steps. Whether a
  run touches this branch depends on how far Newton overshoots.

The parameters of the run were ``F0 19100, FI 1910, DU 50, S0 24460,
R1 0.018888, R2 -0.05, R3 1.0, R4 0.0, alpha 0.8, beta 1.05`` (N, mm).
``HankinsonSection2d`` overrides ``F0``, ``S0`` and ``K1`` per fastener with
the grain angle, so ``DF`` differs slightly from fastener to fastener.

Possible changes (not tried yet):

* Make the failure branch continuous: soften from the envelope down to zero
  over a small slip range instead of jumping to ``1e-8``. Alternatively, keep
  a small but finite trial stiffness (for example ``R4*S0`` or a fraction of
  ``S0``) when the *committed* state has not failed yet, so one overshooting
  iterate does not remove the fastener's stiffness.
* Return a non-zero error code from ``setTrialStrain`` for a trial past ``DF``
  only if callers handle it. Today 0 is returned, and the algorithm cannot
  tell that the iterate is unphysical.

2. Message flood
----------------

The message is printed on every call that lands in this branch. That
includes every call after a fastener has really failed (committed
``LPATH == 0``). In a collapse run it can produce hundreds of thousands of
lines, which buries every other warning.

Possible change: print once per material instance (a flag set in
``commitState`` when the committed state first reaches ``LPATH == 0``), or
only under a verbosity setting.

3. Failure displacement formula: comment and code differ
--------------------------------------------------------

The comment above the check gives the corrected criterion (McDonald,
2005-09-20) as::

   DF1 = (FU - FI - (R2*S0*DU)) / (S0*(R4 - R2))

The code computes ``FU + FI``. For the parameters above this gives
``DF1 = 86.07`` mm (code) instead of ``82.94`` mm (comment). ``DF`` is
``min(DF1, DF2)`` with ``DF2 = 84.51`` mm, so the choice decides whether
``DF1`` or ``DF2`` governs. Check this against the original SAWS/CASHEW
Fortran (subroutine ``HYSTR``) before changing either one.
