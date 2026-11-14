! SPDX-License-Identifier: AGPL-3.0-or-later
!--------------------------------------------------------------------------------------------------
!> @brief Local (per-cell) damage integration for the grid solver.
!
!> Reproduces DAMASK 2.0.3's `damage local` homogenization, which DAMASK 3 dropped.
!> DAMASK2's `damage_local_updateState` reads, in full:
!>
!>     phi = max(residualStiffness, min(1.0_pReal, phi + subdt*phiDot))
!>
!> i.e. explicit forward Euler on dphi/dt = f(phi), evaluated independently in every
!> cell, with no gradient term and no mobility. This module is that update and nothing
!> else. It deliberately does NOT solve
!>
!>     mu*dphi/dt = div(K grad phi) + f(phi)
!>
!> which is what grid_damage_spectral does. There is therefore no length scale, no
!> PETSc solve, and no FFT: cells never exchange information, so a cell reaching the
!> phi_min floor cannot make the damage operator singular. That is the whole point --
!> the nonlocal solver terminates a few increments after damage nucleates, because a
!> failed cell drives the Green operator singular, whereas the published DAMASK2 runs
!> ran to completion.
!>
!> The source term f(phi) is taken from homogenization_f_phi, i.e. the same
!> phase_f_phi that the spectral solver uses. phase_damage.f90 documents it as
!> "identical to DAMASK2 source_damage_isoDuctile_getRateAndItsTangent", so the
!> constitutive response here is DAMASK2's, unchanged.
!>
!> BRANCH local-gradient-damage: if a phase sets l_c > 0, the update becomes
!>     dphi/dt = f(phi) + div(D grad phi),   D = tr(K)/(3 mu),  K = l_c**2 I
!> integrated explicitly (conservative differences, harmonic-mean face diffusivity,
!> sub-steps inside the stability limit). No global solve, so a failed cell cannot make
!> an operator singular. Phases with l_c = 0 are no-flux and stay purely local; with
!> l_c = 0 everywhere the code path is the unchanged local update below.
!>
!> CAVEAT, to be stated in any publication using this module: a local damage model
!> with softening is mesh dependent. Refining the grid narrows the damage band toward
!> a single cell and drives the dissipated fracture energy toward zero. This module
!> exists to reproduce a published DAMASK2 study at its original resolution, not
!> because local damage is the better model.
!--------------------------------------------------------------------------------------------------
module grid_damage_local
#include <petsc/finclude/petscsys.h>
  use PETScSys
#ifndef PETSC_EXPOSES_MPI
  use MPI_f08
#endif

  use prec
  use parallelization
  use IO
  use misc
  use CLI
  use HDF5_utilities
  use HDF5
  use spectral_utilities
  use discretization_grid
  use homogenization
  use types
  use config

#ifndef PETSC_EXPOSES_MPIF90
  implicit none(type,external)
#else
  implicit none
#endif
  private

  type :: tNumerics
    real(pREAL) :: &
      phi_min, &                                                                                    !< non-zero residual damage (DAMASK2: residualStiffness)
      eps_damage_atol, &                                                                            !< absolute tolerance for staggered damage convergence
      eps_damage_rtol                                                                               !< relative tolerance for staggered damage convergence
    logical :: &
      irreversible                                                                                  !< forbid healing (phi <= phi_lastInc)
  end type tNumerics

  type(tNumerics) :: num

  ! Optional gradient regularisation (branch local-gradient-damage):
  !   dphi/dt = f(phi) + div(D grad phi),  D = tr(K)/(3 mu),  K = l_c**2 I (phase_K_phi)
  ! solved explicitly with conservative 5/7-point differences on the periodic grid,
  ! face diffusivity = harmonic mean of the two cells (zero if either cell has l_c = 0,
  ! so a phase with l_c = 0 is a no-flux boundary and keeps the purely local update).
  ! Active only if some cell has D > 0; otherwise the update is the unchanged local one.
  logical :: gradient_active = .false.
  real(pREAL), dimension(:,:,:), allocatable :: Dcell

  real(pREAL), dimension(:,:,:), allocatable :: &
    phi, &                                                                                          !< current damage field
    phi_lastInc, &                                                                                  !< field of previous increment
    phi_stagInc                                                                                     !< field of previous staggered iteration

  public :: &
    grid_damage_local_init, &
    grid_damage_local_solution, &
    grid_damage_local_restartWrite, &
    grid_damage_local_forward

contains

!--------------------------------------------------------------------------------------------------
!> @brief Allocate all necessary fields and fill them with data, potentially from restart file.
!--------------------------------------------------------------------------------------------------
subroutine grid_damage_local_init(num_grid_damage)

  type(tDict), pointer, intent(in) :: num_grid_damage

  integer(HID_T) :: fileHandle, groupHandle
  real(pREAL), dimension(1,product(cells(1:2))*cells3) :: tempN
  character(len=:), allocatable :: extmsg


  print'(/,1x,a)', '<<<+-  grid_local_damage init  -+>>>'

  print'(/,1x,a)', 'local (per-cell) damage, reproducing DAMASK 2.0.3 `damage local`'
  print'(  1x,a)', 'optional gradient term div(K grad phi)/mu if l_c > 0 (branch local-gradient-damage)'

  if (.not. homogenization_damage_active()) call IO_error(501,ext_msg='damage')

!-------------------------------------------------------------------------------------------------
! read numerical parameters and do sanity checks
! Same dict path and key names as the spectral solver (solver -> grid -> damage) so a
! case can be switched between the two by editing only the load file. N_iter_max and
! the PETSc options are meaningless here and are ignored if present.
  num%eps_damage_atol = num_grid_damage%get_asReal('eps_abs_phi',defaultVal=1.0e-2_pREAL)
  num%eps_damage_rtol = num_grid_damage%get_asReal('eps_rel_phi',defaultVal=1.0e-6_pREAL)
  num%phi_min         = num_grid_damage%get_asReal('phi_min',    defaultVal=1.0e-6_pREAL)
  ! DAMASK2 clamped only to [residualStiffness, 1] and did NOT forbid healing, so the
  ! default here is .false. to match it. The spectral solver always enforces
  ! irreversibility (grid_damage_spectral.f90:370, min(...,phi_lastInc)).
  num%irreversible    = num_grid_damage%get_asBool('phi_irreversible',defaultVal=.false.)

  extmsg = ''
  if (num%eps_damage_atol <= 0.0_pREAL) extmsg = trim(extmsg)//' eps_abs_phi'
  if (num%eps_damage_rtol <= 0.0_pREAL) extmsg = trim(extmsg)//' eps_rel_phi'
  if (num%phi_min <= 0.0_pREAL .or. num%phi_min > 1.0_pREAL) &
                                           extmsg = trim(extmsg)//' phi_min'

  if (extmsg /= '') call IO_error(301,ext_msg=trim(extmsg))

!--------------------------------------------------------------------------------------------------
! init fields
  allocate(phi        (cells(1),cells(2),cells3), source=1.0_pREAL)
  allocate(phi_lastInc(cells(1),cells(2),cells3), source=1.0_pREAL)
  allocate(phi_stagInc(cells(1),cells(2),cells3), source=1.0_pREAL)

  restartRead: if (CLI_restartInc /= -1) then
    print'(/,1x,a,1x,i0)', 'loading restart data of increment', CLI_restartInc

    fileHandle  = HDF5_openFile(CLI_jobName//'_restart.hdf5','r')
    groupHandle = HDF5_openGroup(fileHandle,'solver')
    call HDF5_read(tempN,groupHandle,'phi',.false.)
    phi = reshape(tempN,[cells(1),cells(2),cells3])
    call HDF5_read(tempN,groupHandle,'phi_lastinc',.false.)
    phi_lastInc = reshape(tempN,[cells(1),cells(2),cells3])
    phi_stagInc = phi_lastInc
    call HDF5_closeGroup(groupHandle)
    call HDF5_closeFile(fileHandle)
  else
    phi = discretization_grid_getScalarInitialCondition('phi')
    phi_lastInc = phi
    phi_stagInc = phi_lastInc
  end if restartRead

  call homogenization_set_phi(reshape(phi,[product(cells(1:2))*cells3]))

  allocate(Dcell(cells(1),cells(2),cells3), source=0.0_pREAL)
  call damage_local_diffusivity()
  if (gradient_active) then
    if (worldsize /= 1_MPI_INTEGER_KIND) &
      call IO_error(301,ext_msg='gradient-regularised local damage needs a single MPI rank')
    print'(/,1x,a,es12.4,a)', 'gradient regularisation active: max D = ', maxval(Dcell), ' m^2/s'
    print'(  1x,a,i0,a,i0)', 'cells with D > 0: ', count(Dcell > 0.0_pREAL), ' of ', size(Dcell)
  end if
  flush(IO_STDOUT)

end subroutine grid_damage_local_init


!--------------------------------------------------------------------------------------------------
!> @brief Cell diffusivity D = tr(K)/(3 mu) from the phase damage keys l_c and mu.
!--------------------------------------------------------------------------------------------------
subroutine damage_local_diffusivity()

  integer :: i, j, k, ce
  real(pREAL) :: mu, D
  real(pREAL), dimension(3,3) :: Kmat


  ce = 0
  do k = 1, cells3;  do j = 1, cells(2);  do i = 1, cells(1)
    ce = ce + 1
    Kmat = homogenization_K_phi(ce)
    mu = homogenization_mu_phi(ce)
    D  = 0.0_pREAL
    if (mu > 0.0_pREAL) D = (Kmat(1,1)+Kmat(2,2)+Kmat(3,3))/(3.0_pREAL*mu)
    if (.not. (D >= 0.0_pREAL .and. D < huge(1.0_pREAL))) D = 0.0_pREAL                            ! NaN/Inf guard
    Dcell(i,j,k) = D
  end do; end do; end do
  gradient_active = any(Dcell > 0.0_pREAL)

end subroutine damage_local_diffusivity


!--------------------------------------------------------------------------------------------------
!> @brief div(D grad phi) with periodic neighbours and harmonic-mean face diffusivities.
!--------------------------------------------------------------------------------------------------
subroutine damage_local_divflux(p,L)

  real(pREAL), dimension(cells(1),cells(2),cells3), intent(in)  :: p
  real(pREAL), dimension(cells(1),cells(2),cells3), intent(out) :: L

  integer :: i, j, k, ip, im, jp, jm, kp, km
  real(pREAL) :: h1, h2, h3


  h1 = (geomSize(1)/real(cells(1),pREAL))**2
  h2 = (geomSize(2)/real(cells(2),pREAL))**2
  h3 = (geomSize(3)/real(cells(3),pREAL))**2
  L = 0.0_pREAL
  do k = 1, cells3;  do j = 1, cells(2);  do i = 1, cells(1)
    if (Dcell(i,j,k) <= 0.0_pREAL) cycle
    ip = modulo(i,cells(1))+1;  im = modulo(i-2,cells(1))+1
    jp = modulo(j,cells(2))+1;  jm = modulo(j-2,cells(2))+1
    L(i,j,k) = ( hm(Dcell(i,j,k),Dcell(ip,j,k))*(p(ip,j,k)-p(i,j,k)) &
               - hm(Dcell(i,j,k),Dcell(im,j,k))*(p(i,j,k)-p(im,j,k)) )/h1 &
             + ( hm(Dcell(i,j,k),Dcell(i,jp,k))*(p(i,jp,k)-p(i,j,k)) &
               - hm(Dcell(i,j,k),Dcell(i,jm,k))*(p(i,j,k)-p(i,jm,k)) )/h2
    if (cells(3) > 1) then
      kp = modulo(k,cells(3))+1;  km = modulo(k-2,cells(3))+1
      L(i,j,k) = L(i,j,k) &
               + ( hm(Dcell(i,j,k),Dcell(i,j,kp))*(p(i,j,kp)-p(i,j,k)) &
                 - hm(Dcell(i,j,k),Dcell(i,j,km))*(p(i,j,k)-p(i,j,km)) )/h3
    end if
  end do; end do; end do

  contains

  pure function hm(a,b)
    real(pREAL), intent(in) :: a, b
    real(pREAL) :: hm
    hm = 0.0_pREAL
    if (a > 0.0_pREAL .and. b > 0.0_pREAL) hm = 2.0_pREAL*a*b/(a+b)
  end function hm

end subroutine damage_local_divflux


!--------------------------------------------------------------------------------------------------
!> @brief Integrate the local damage evolution over one time increment.
!
!> DAMASK2:  phi = max(residualStiffness, min(1.0, phi + subdt*phiDot))
!>
!> phiDot is evaluated at the current phi (not phi_lastInc) and the ODE is integrated
!> with adaptive sub-stepping: at each sub-step the largest dt that keeps every cell
!> above phi_min is used.  This prevents the catastrophic single-step crash observed
!> with high-N isoductile (phi^N blowup drives phi from ~0.7 to phi_min in one step,
!> degrading C66*phi**2 to ~1e-6 and killing the mechanical solver).  DAMASK 2's
!> damage_local had equivalent sub-stepping via its inner loop.
!--------------------------------------------------------------------------------------------------
function grid_damage_local_solution(Delta_t) result(solution)

  real(pREAL), intent(in) :: Delta_t                                                                !< increment in time for current solution

  type(tSolutionState) :: solution
  integer :: i, j, k, ce
  real(pREAL) :: phi_min_, phi_max_, stagNorm
  real(pREAL) :: t_remain, dt_sub, dt_sub_safe, floor_tol
  real(pREAL), dimension(cells(1),cells(2),cells3) :: phi_dot, divflux
  real(pREAL) :: dt_diff, invh2
  integer(MPI_INTEGER_KIND) :: err_MPI


!-----------------------------------------------------------------------------------------------
! Sub-step the forward-Euler update.  phi_dot = f(phi) = 1 - phi*D is evaluated at the
! current phi and integrated with the largest safe sub-step that keeps every cell above
! phi_min.  This is mathematically equivalent to DAMASK 2's damage_local inner loop.
! With l_c > 0 the term div(D grad phi) is added and the sub-step is also limited by the
! explicit stability bound dt <= 0.9/(2 D_max sum_d 1/h_d**2).
!-----------------------------------------------------------------------------------------------
  dt_diff = huge(1.0_pREAL)
  if (gradient_active) then
    call damage_local_diffusivity()
    invh2 = (real(cells(1),pREAL)/geomSize(1))**2 + (real(cells(2),pREAL)/geomSize(2))**2
    if (cells(3) > 1) invh2 = invh2 + (real(cells(3),pREAL)/geomSize(3))**2
    if (maxval(Dcell) > 0.0_pREAL) dt_diff = 0.9_pREAL/(2.0_pREAL*maxval(Dcell)*invh2)
  end if
  phi = phi_lastInc                                                                              ! start from last-increment field
  t_remain = Delta_t
  floor_tol = 100.0_pREAL*epsilon(1.0_pREAL)
  do while (t_remain > 0.0_pREAL)

    ! evaluate phiDot = f(phi) at current phi
    ce = 0
    do k = 1, cells3;  do j = 1, cells(2);  do i = 1, cells(1)
      ce = ce + 1
      phi_dot(i,j,k) = homogenization_f_phi(phi(i,j,k),ce)
    end do; end do; end do
    if (gradient_active) then
      call damage_local_divflux(phi,divflux)
      phi_dot = phi_dot + divflux
    end if

    ! A cell already at the residual-stiffness floor must not constrain the
    ! next safe step to zero.  Freeze only further degradation; retain a
    ! positive phi_dot so the historical reversible local model can heal.
    where (phi <= num%phi_min + floor_tol .and. phi_dot < 0.0_pREAL)
      phi_dot = 0.0_pREAL
    end where

    ! find largest sub-step that keeps every cell >= phi_min
    ! (and, with the gradient term, inside the explicit diffusion stability limit)
    dt_sub = t_remain
    if (gradient_active) dt_sub = min(dt_sub, dt_diff)
    do k = 1, cells3;  do j = 1, cells(2);  do i = 1, cells(1)
      if (phi_dot(i,j,k) < 0.0_pREAL .and. phi(i,j,k) > num%phi_min + floor_tol) then
        dt_sub_safe = (num%phi_min - phi(i,j,k)) / phi_dot(i,j,k)
        if (dt_sub_safe < dt_sub) dt_sub = dt_sub_safe
      end if
    end do; end do; end do
    ! With the gradient term a cell at the floor is lifted just above it by diffusion from its
    ! neighbours, and the limiter above then drives dt_sub towards zero (endless loop, G1/G4
    ! screen runs 2026-11-14). Floor the sub-step; the clamp below keeps phi >= phi_min.
    if (gradient_active) dt_sub = min(t_remain, max(dt_sub, 1.0e-6_pREAL*Delta_t))

    ! advance phi by dt_sub
    ce = 0
    do k = 1, cells3;  do j = 1, cells(2);  do i = 1, cells(1)
      ce = ce + 1
      phi(i,j,k) = phi(i,j,k) + dt_sub * phi_dot(i,j,k)
    end do; end do; end do

    phi = max(num%phi_min, min(1.0_pREAL, phi))
    where (phi <= num%phi_min + floor_tol) phi = num%phi_min
    if (dt_sub >= t_remain*(1.0_pREAL - floor_tol)) then
      t_remain = 0.0_pREAL
    else
      t_remain = t_remain - dt_sub
    end if
  end do

  if (num%irreversible) phi = min(phi,phi_lastInc)

  call homogenization_set_phi(reshape(phi,[product(cells(1:2))*cells3]))

!--------------------------------------------------------------------------------------------------
! There is no iterative solve, so the field solution itself never fails to converge --
! any non-convergence of the increment comes from the mechanical solver. The staggered
! check is still needed so the mechanical/damage staggered loop terminates.
  solution%converged        = .true.
  solution%iterationsNeeded = 1

  stagNorm = maxval(abs(phi - phi_stagInc))
  phi_min_ = minval(phi)
  phi_max_ = maxval(phi)
  call MPI_Allreduce(MPI_IN_PLACE,stagNorm,1_MPI_INTEGER_KIND,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD,err_MPI)
  call parallelization_chkerr(err_MPI)
  call MPI_Allreduce(MPI_IN_PLACE,phi_min_,1_MPI_INTEGER_KIND,MPI_DOUBLE,MPI_MIN,MPI_COMM_WORLD,err_MPI)
  call parallelization_chkerr(err_MPI)
  call MPI_Allreduce(MPI_IN_PLACE,phi_max_,1_MPI_INTEGER_KIND,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD,err_MPI)
  call parallelization_chkerr(err_MPI)

  solution%stagConverged = stagNorm < max(num%eps_damage_atol, num%eps_damage_rtol*phi_max_)
  call MPI_Allreduce(MPI_IN_PLACE,solution%stagConverged,1_MPI_INTEGER_KIND,MPI_LOGICAL,MPI_LAND,MPI_COMM_WORLD,err_MPI)
  call parallelization_chkerr(err_MPI)

  phi_stagInc = phi

  print'(/,1x,a)', '... local damage updated ..........................................'
  ! Identical format to grid_damage_spectral_solution: existing log post-processing
  ! greps "Delta Damage" and takes field 4 as the minimum phi.
  print'(/,1x,a,f8.6,2x,f8.6,2x,e11.4)', 'Minimum|Maximum|Delta Damage      = ', phi_min_, phi_max_, stagNorm
  print'(/,1x,a)', '==========================================================================='
  flush(IO_STDOUT)

end function grid_damage_local_solution


!--------------------------------------------------------------------------------------------------
!> @brief Set DAMASK data to current solver status.
!--------------------------------------------------------------------------------------------------
subroutine grid_damage_local_forward(cutBack)

  logical, intent(in) :: cutBack


  if (cutBack) then
    call homogenization_set_phi(reshape(phi_lastInc,[product(cells(1:2))*cells3]))
    phi         = phi_lastInc
    phi_stagInc = phi_lastInc
  else
    phi_lastInc = phi
  end if

end subroutine grid_damage_local_forward


!--------------------------------------------------------------------------------------------------
!> @brief Write current solver and constitutive data for restart to file.
!--------------------------------------------------------------------------------------------------
subroutine grid_damage_local_restartWrite()

  integer(HID_T) :: fileHandle, groupHandle


  print'(1x,a)', 'saving damage solver data required for restart'; flush(IO_STDOUT)

  fileHandle  = HDF5_openFile(CLI_jobName//'_restart.hdf5','a')
  groupHandle = HDF5_openGroup(fileHandle,'solver')
  call HDF5_write(reshape(phi,[1,product(cells(1:2))*cells3]),groupHandle,'phi')
  call HDF5_write(reshape(phi_lastInc,[1,product(shape(phi_lastInc))]),groupHandle,'phi_lastinc')
  call HDF5_closeGroup(groupHandle)
  call HDF5_closeFile(fileHandle)

end subroutine grid_damage_local_restartWrite

end module grid_damage_local
