! WRF-Chem's compiled gas solver (KPP's Rosenbrock integrator for CBM-Z) on recorded levels; gas_solver.py builds and feeds it.
! One line per level: KPP's counts (function calls, Jacobians, attempts, accepted, rejected after the first step,
! factorizations, solves, singular), its status, microseconds per call, and the largest difference from the recorded
! result, relative to it (or to 1000 molecules/cm3).
program gas_solver
  use cbmz_mosaic_Precision, only: dp
  use cbmz_mosaic_Parameters
  use cbmz_mosaic_Integrator
  implicit none
  integer :: n, i, m, repeat, icntrl(20), istatus(20), ierr
  integer(8) :: c0, c1, rate
  real(dp) :: t0, t1, rcntrl(20), rstatus(20), start(NVAR), var(NVAR), fix(NFIX), rconst(NREACT)
  real(dp) :: atol(NSPEC), rtol(NSPEC), irr(NREACT), want(NVAR)
  read (*, *) n, repeat
  do i = 1, n
    read (*, *) t0, t1
    read (*, *) icntrl
    read (*, *) rcntrl
    read (*, *) atol
    read (*, *) rtol
    read (*, *) start
    read (*, *) fix
    read (*, *) rconst
    read (*, *) want
    call system_clock(c0, rate)
    do m = 1, repeat
      var = start
      irr = 0
      call cbmz_mosaic_INTEGRATE(t0, t1, fix, var, rconst, atol, rtol, irr, ICNTRL_U=icntrl, RCNTRL_U=rcntrl, &
                                 ISTATUS_U=istatus, RSTATUS_U=rstatus, IERR_U=ierr)
    end do
    call system_clock(c1)
    print '(9i7,2es12.3)', istatus(1:8), ierr, 1.e6_dp*(c1 - c0)/rate/repeat, maxval(abs(var - want)/max(abs(want), 1.e3_dp))
  end do
end program gas_solver
