! SPDX-License-Identifier: AGPL-3.0-or-later
!--------------------------------------------------------------------------------------------------
!> @brief internal microstructure state for all damage sources and kinematics constitutive models
!--------------------------------------------------------------------------------------------------
submodule(phase) damage

  type :: tDamageParameters
    real(pREAL) :: &
      mu = 0.0_pREAL, &                                                                             !< viscosity
      l_c = 0.0_pREAL, &                                                                            !< characteristic length
      k_res = 0.0_pREAL                                                                             !< residual stiffness fraction of the fully damaged phase
  end type tDamageParameters

  integer :: phase_damage_maxSizeDotState

  type :: tFieldQuantities
    real(pREAL), dimension(:), allocatable :: phi
  end type tFieldQuantities


  type(tFieldQuantities), dimension(:), allocatable :: current

  type(tDamageParameters), dimension(:), allocatable :: param

  interface

    module function anisobrittle_init() result(mySources)
      logical, dimension(:), allocatable :: mySources
    end function anisobrittle_init

    module function isobrittle_init() result(mySources)
      logical, dimension(:), allocatable :: mySources
    end function isobrittle_init

    module function isoductile_init() result(mySources)
      logical, dimension(:), allocatable :: mySources
    end function isoductile_init

    module function isobrittle_damask2_init() result(mySources)
      logical, dimension(:), allocatable :: mySources
    end function isobrittle_damask2_init

    module subroutine isobrittle_damask2_deltaState(C, Fe, ph, en)
      integer, intent(in) :: ph,en
      real(pREAL),  intent(in), dimension(3,3) :: &
        Fe
      real(pREAL),  intent(in), dimension(6,6) :: &
        C
    end subroutine isobrittle_damask2_deltaState

    module function isobrittle_damask2_f_phi(phi,ph,en) result(f)
      real(pREAL), intent(in) :: phi
      integer,     intent(in) :: ph,en
      real(pREAL) :: f
    end function isobrittle_damask2_f_phi

    module subroutine isobrittle_damask2_result(phase,group)
      integer,          intent(in) :: phase
      character(len=*), intent(in) :: group
    end subroutine isobrittle_damask2_result

    module function isobrittle_damask2_split(ph) result(split)
      integer, intent(in) :: ph
      integer :: split
    end function isobrittle_damask2_split


    module subroutine isobrittle_deltaState(C, Fe, ph, en)
      integer, intent(in) :: ph,en
      real(pREAL),  intent(in), dimension(3,3) :: &
        Fe
      real(pREAL),  intent(in), dimension(6,6) :: &
        C
    end subroutine isobrittle_deltaState


    module subroutine anisobrittle_dotState(M_i, ph, en)
      integer, intent(in) :: ph,en
      real(pREAL),  intent(in), dimension(3,3) :: &
        M_i
    end subroutine anisobrittle_dotState

    module subroutine isoductile_dotState(ph, en)
      integer, intent(in) :: ph,en
    end subroutine isoductile_dotState


    module subroutine anisobrittle_result(phase,group)
      integer,          intent(in) :: phase
      character(len=*), intent(in) :: group
    end subroutine anisobrittle_result

    module subroutine isobrittle_result(phase,group)
      integer,          intent(in) :: phase
      character(len=*), intent(in) :: group
    end subroutine isobrittle_result

    module subroutine isoductile_result(phase,group)
      integer,          intent(in) :: phase
      character(len=*), intent(in) :: group
    end subroutine isoductile_result

 end interface

contains

!----------------------------------------------------------------------------------------------
!< @brief Initialize damage mechanisms.
!----------------------------------------------------------------------------------------------
module subroutine damage_init()

  integer :: &
    ph, &
    Nmembers
  type(tDict), pointer :: &
    phases, &
    phase, &
    damage
  character(len=:), allocatable :: &
    refs, &
    extmsg
  logical:: damage_active


  print'(/,1x,a)', '<<<+-  phase:damage init  -+>>>'


  phases => config_material%get_dict('phase')
  allocate(current(size(phases)))
  allocate(damageState(size(phases)))
  allocate(param(size(phases)))

  extmsg = ''
  damage_active = .false.
  do ph = 1,size(phases)

    Nmembers = count(material_ID_phase == ph)
    allocate(current(ph)%phi(Nmembers),source=1.0_pREAL)

    phase => phases%get_dict(ph)
    damage => phase%get_dict('damage',defaultVal=emptyDict)

    if (size(damage) > 0) then
      damage_active = .true.

      print'(/,1x,a,i0,a)', 'phase ',ph,': '//phases%key(ph)
      refs = config_listReferences(damage,indent=3)
      if (len(refs) > 0) print'(/,1x,a)', refs

      param(ph)%mu = damage%get_asReal('mu')
      param(ph)%l_c = damage%get_asReal('l_c')
      param(ph)%k_res = damage%get_asReal('k_res',defaultVal=0.0_pREAL)

      ! sanity checks
      if (param(ph)%mu  < 0.0_pREAL)  extmsg = trim(extmsg)//' mu'
      if (param(ph)%l_c < 0.0_pREAL)  extmsg = trim(extmsg)//' l_c'
      if (param(ph)%k_res < 0.0_pREAL .or. param(ph)%k_res >= 1.0_pREAL)  extmsg = trim(extmsg)//' k_res'
      if (extmsg /= '') call IO_error(211,ext_msg=trim(extmsg))

    end if

  end do

  allocate(damage_type(size(phases)), source = UNDEFINED)

  where(isobrittle_init()  ) damage_type = DAMAGE_ISOBRITTLE
  where(anisobrittle_init()) damage_type = DAMAGE_ANISOBRITTLE
  where(isoductile_init()  ) damage_type = DAMAGE_ISODUCTILE
  where(isobrittle_damask2_init()) damage_type = DAMAGE_ISOBRITTLE_DAMASK2
  phase_damage_maxSizeDotState = maxval(damageState%sizeDotState)

  if (damage_active) then
    do ph = 1,size(phases)
      phase => phases%get_dict(ph)
      damage => phase%get_dict('damage',defaultVal=emptyDict)
      if (any(damage%keys() == 'type') .and. damage_type(ph) == UNDEFINED) &
        call IO_error(200,label1='damage',ext_msg=damage%get_asStr('type'))
    end do
  end if

end subroutine damage_init


!--------------------------------------------------------------------------------------------------
!> @brief t.b.d.
!--------------------------------------------------------------------------------------------------
module function phase_damage_constitutive(Delta_t,co,ce) result(status)

  real(pREAL), intent(in) :: Delta_t
  integer, intent(in) :: &
    co, &
    ce
  integer(kind(STATUS_OK)) :: status

  integer :: &
    ph, en


  ph = material_ID_phase(co,ce)
  en = material_entry_phase(co,ce)

  status = integrateDamageState(Delta_t,ph,en)

end function phase_damage_constitutive


!--------------------------------------------------------------------------------------------------
!> @brief Return the degraded/modified elasticity matrix.
!--------------------------------------------------------------------------------------------------
module function phase_damage_C66(C66,ph,en) result(C66_degraded)

  real(pREAL), dimension(6,6), intent(in)  :: C66
  integer,                     intent(in)  :: ph,en
  real(pREAL), dimension(6,6) :: C66_degraded


  damageType: select case (damage_type(ph))
    case (DAMAGE_ISOBRITTLE, DAMAGE_ISODUCTILE, DAMAGE_ISOBRITTLE_DAMASK2) damageType
      C66_degraded = C66 * damage_g(ph,en)
    case default damageType
      C66_degraded = C66
  end select damageType

end function phase_damage_C66


!--------------------------------------------------------------------------------------------------
!> @brief Degraded elasticity matrix that may depend on the strain E (lattice configuration).
!> @details For isobrittle_damask2 with `split: volumetric-deviatoric` (Amor et al. 2009, isotropic C):
!> C_eff = phi**2 (K H(trE) I(x)I + 2G P_dev) + K H(-trE) I(x)I, so S = C_eff : E exactly and the
!> existing Hooke tangent applies piecewise. Otherwise identical to phase_damage_C66.
!--------------------------------------------------------------------------------------------------
module function phase_damage_C66_E(C66,E,ph,en) result(C66_degraded)

  real(pREAL), dimension(6,6), intent(in)  :: C66
  real(pREAL), dimension(3,3), intent(in)  :: E
  integer,                     intent(in)  :: ph,en
  real(pREAL), dimension(6,6) :: C66_degraded

  real(pREAL), dimension(6,6) :: vol, dev
  real(pREAL) :: K, G, g_phi
  integer :: i


  if (damage_type(ph) == DAMAGE_ISOBRITTLE_DAMASK2) then
    if (isobrittle_damask2_split(ph) == 1) then
      K = (C66(1,1)+2.0_pREAL*C66(1,2))/3.0_pREAL
      G = C66(4,4)
      g_phi = damage_g(ph,en)
      vol = 0.0_pREAL
      vol(1:3,1:3) = 1.0_pREAL
      dev = 0.0_pREAL
      do i = 1,3
        dev(i,1:3) = -2.0_pREAL*G/3.0_pREAL
        dev(i,i)   =  4.0_pREAL*G/3.0_pREAL
        dev(i+3,i+3) = G                                                                            ! engineering shear strain in Voigt notation
      end do
      if (math_trace33(E) > 0.0_pREAL) then
        C66_degraded = g_phi*(K*vol + dev)
      else
        C66_degraded = g_phi*dev + K*vol
      end if
      return
    end if
  end if
  C66_degraded = phase_damage_C66(C66,ph,en)

end function phase_damage_C66_E


!--------------------------------------------------------------------------------------------------
!> @brief Whether the phase uses the spectral split (stress and tangent from phase_damage_spectral_SC).
!--------------------------------------------------------------------------------------------------
module function phase_damage_spectral(ph) result(spectral)

  integer, intent(in) :: ph
  logical :: spectral


  spectral = .false.
  if (damage_type(ph) == DAMAGE_ISOBRITTLE_DAMASK2) spectral = isobrittle_damask2_split(ph) == 2

end function phase_damage_spectral


!--------------------------------------------------------------------------------------------------
!> @brief 2PK stress and its tangent dS/dE for the spectral split (Miehe et al. 2010, isotropic C).
!> @details psi = phi**2 psi+ + psi-, psi+- = lambda/2 <trE>+-^2 + mu sum <E_i>+-^2, so
!> S = lambda w_v trE I + sum_i 2mu w_i E_i n_i(x)n_i with w = phi**2 for positive, 1 for negative
!> arguments. Tangent: lambda w_v I(x)I + sum_i 2mu w_i N_i(x)N_i + sum_{i/=j} theta_ij M_ij(x)M_ij,
!> N_i = n_i(x)n_i, M_ij = sym(n_i(x)n_j), theta_ij = (g_i-g_j)/(E_i-E_j) with g_i = 2mu w_i E_i
!> (mean slope for equal eigenvalues). Lambda = C66(1,2), mu = C66(4,4).
!--------------------------------------------------------------------------------------------------
module subroutine phase_damage_spectral_SC(C66,E,ph,en,S,C)

  real(pREAL), dimension(6,6),     intent(in)  :: C66
  real(pREAL), dimension(3,3),     intent(in)  :: E
  integer,                         intent(in)  :: ph,en
  real(pREAL), dimension(3,3),     intent(out) :: S
  real(pREAL), dimension(3,3,3,3), intent(out) :: C

  real(pREAL), dimension(3)   :: E_i, w, g, dg
  real(pREAL), dimension(3,3) :: v, N_i, M_ij
  real(pREAL) :: lambda, mu, g_phi, w_v, trE, theta, tol
  integer :: i, j, k, l, m


  lambda = C66(1,2)
  mu     = C66(4,4)
  g_phi  = damage_g(ph,en)

  call math_eigh33(E_i,v,E)
  trE = math_trace33(E)
  w_v = merge(g_phi,1.0_pREAL,trE > 0.0_pREAL)
  w   = merge(g_phi,1.0_pREAL,E_i > 0.0_pREAL)
  g   = 2.0_pREAL*mu*w*E_i
  dg  = 2.0_pREAL*mu*w
  tol = 1.0e-12_pREAL*maxval(abs(E_i))

  S = lambda*w_v*trE*math_I3
  do k = 1,3; do l = 1,3; do i = 1,3; do j = 1,3
    C(i,j,k,l) = lambda*w_v*math_I3(i,j)*math_I3(k,l)
  end do; end do; end do; end do

  do m = 1,3
    N_i = math_outer(v(1:3,m),v(1:3,m))
    S = S + g(m)*N_i
    do k = 1,3; do l = 1,3
      C(1:3,1:3,k,l) = C(1:3,1:3,k,l) + dg(m)*N_i*N_i(k,l)
    end do; end do
  end do

  do m = 1,3; do i = 1,3
    if (i == m) cycle
    if (abs(E_i(m)-E_i(i)) > tol) then
      theta = (g(m)-g(i))/(E_i(m)-E_i(i))
    else
      theta = 0.5_pREAL*(dg(m)+dg(i))
    end if
    M_ij = 0.5_pREAL*(math_outer(v(1:3,m),v(1:3,i)) + math_outer(v(1:3,i),v(1:3,m)))
    do k = 1,3; do l = 1,3
      C(1:3,1:3,k,l) = C(1:3,1:3,k,l) + theta*M_ij*M_ij(k,l)
    end do; end do
  end do; end do

end subroutine phase_damage_spectral_SC


!--------------------------------------------------------------------------------------------------
!> @brief Restore data after homog cutback.
!--------------------------------------------------------------------------------------------------
module subroutine damage_restore(ce)

  integer, intent(in) :: ce

  integer :: &
    co


  do co = 1,homogenization_Nconstituents(material_ID_homogenization(ce))
    if (damageState(material_ID_phase(co,ce))%sizeState > 0) &
    damageState(material_ID_phase(co,ce))%state( :,material_entry_phase(co,ce)) = &
      damageState(material_ID_phase(co,ce))%state0(:,material_entry_phase(co,ce))
  end do

end subroutine damage_restore


!----------------------------------------------------------------------------------------------
!< @brief returns local part of nonlocal damage driving force
!----------------------------------------------------------------------------------------------
module function phase_f_phi(phi,co,ce) result(f)

  integer, intent(in) :: ce,co
  real(pREAL), intent(in) :: &
    phi                                                                                             !< damage parameter
  real(pREAL) :: &
    f

  integer :: &
    ph, &
    en


  ph = material_ID_phase(co,ce)
  en = material_entry_phase(co,ce)

  select case(damage_type(ph))
    case(DAMAGE_ISOBRITTLE,DAMAGE_ANISOBRITTLE)
      f = 1.0_pREAL &
        - 2.0_pREAL * phi*damageState(ph)%state(1,en)                                               ! ToDo: MD: seems to be phi**2
    case(DAMAGE_ISODUCTILE)
      f = 1.0_pREAL &
        - phi*damageState(ph)%state(1,en)                                                            ! identical to DAMASK2 source_damage_isoDuctile_getRateAndItsTangent
    case(DAMAGE_ISOBRITTLE_DAMASK2)
      f = isobrittle_damask2_f_phi(phi,ph,en)                                                        ! identical to DAMASK2 source_damage_isoBrittle_getRateAndItsTangent
    case default
      f = 0.0_pREAL
  end select

end function phase_f_phi


!--------------------------------------------------------------------------------------------------
!> @brief integrate stress, state with adaptive 1st order explicit Euler method
!> using Fixed Point Iteration to adapt the stepsize
!--------------------------------------------------------------------------------------------------
function integrateDamageState(Delta_t,ph,en) result(status)

  real(pREAL), intent(in) :: Delta_t
  integer, intent(in) :: &
    ph, &
    en
  integer(kind(STATUS_OK)) :: status

  integer :: &
    NiterationState, &                                                                              !< number of iterations in state loop
    size_so
  real(pREAL) :: &
    zeta
  real(pREAL), dimension(phase_damage_maxSizeDotState) :: &
    r                                                                                               ! state residuum
  real(pREAL), dimension(phase_damage_maxSizeDotState,2) :: source_dotState
  logical :: &
    converged_


  if (damageState(ph)%sizeState == 0) then
    status = STATUS_OK
    return
  end if

  converged_ = .true.
  status = phase_damage_collectDotState(ph,en)
  if (status /= STATUS_OK) return

  size_so = damageState(ph)%sizeDotState
  damageState(ph)%state(1:size_so,en) = damageState(ph)%state0  (1:size_so,en) &
                                      + damageState(ph)%dotState(1:size_so,en) * Delta_t
  source_dotState(1:size_so,2) = 0.0_pREAL

  iteration: do NiterationState = 1, num%nState

    if (nIterationState > 1) source_dotState(1:size_so,2) = source_dotState(1:size_so,1)
    source_dotState(1:size_so,1) = damageState(ph)%dotState(:,en)

    status = phase_damage_collectDotState(ph,en)
    if (status /= STATUS_OK) exit iteration


      zeta = damper(damageState(ph)%dotState(:,en),source_dotState(1:size_so,1),source_dotState(1:size_so,2))
      damageState(ph)%dotState(:,en) = damageState(ph)%dotState(:,en) * zeta &
                                     + source_dotState(1:size_so,1)* (1.0_pREAL - zeta)
      r(1:size_so) = damageState(ph)%state   (1:size_so,en)  &
                   - damageState(ph)%State0  (1:size_so,en)  &
                   - damageState(ph)%dotState(1:size_so,en) * Delta_t
      damageState(ph)%state(1:size_so,en) = damageState(ph)%state(1:size_so,en) - r(1:size_so)
      converged_ = converged_  .and. converged(r(1:size_so), &
                                               damageState(ph)%state(1:size_so,en), &
                                               damageState(ph)%atol(1:size_so))


    if (converged_) then
      status = phase_damage_deltaState(mechanical_F_e(ph,en),ph,en)
      exit iteration
    end if

  end do iteration

  if (.not. converged_) status = STATUS_FAIL_PHASE_DAMAGE_STATE

  contains
  !--------------------------------------------------------------------------------------------------
  !> @brief Calculate the damping for correction of state and dot state.
  !--------------------------------------------------------------------------------------------------
  real(pREAL) pure function damper(omega_0,omega_1,omega_2)
#ifndef __GFORTRAN__
  use prec
  import, none
#endif

  real(pREAL), dimension(:), intent(in) :: &
    omega_0, omega_1, omega_2

  real(pREAL) :: dot_prod12, dot_prod22

  dot_prod12 = dot_product(omega_0-omega_1, omega_1-omega_2)
  dot_prod22 = dot_product(omega_1-omega_2, omega_1-omega_2)

  if (min(dot_product(omega_0,omega_1),dot_prod12) < 0.0_pREAL .and. dot_prod22 > 0.0_pREAL) then
    damper = 0.75_pREAL + 0.25_pREAL * tanh(2.0_pREAL + 4.0_pREAL * dot_prod12 / dot_prod22)
  else
    damper = 1.0_pREAL
  end if

  end function damper

end function integrateDamageState


module subroutine damage_restartWrite(groupHandle,ph)

  integer(HID_T), intent(in) :: groupHandle
  integer, intent(in) :: ph


  select case(damage_type(ph))
    case(DAMAGE_ISOBRITTLE,DAMAGE_ANISOBRITTLE,DAMAGE_ISODUCTILE,DAMAGE_ISOBRITTLE_DAMASK2)
      call HDF5_write(damageState(ph)%state,groupHandle,'omega_damage')
  end select

end subroutine damage_restartWrite


module subroutine damage_restartRead(groupHandle,ph)

  integer(HID_T), intent(in) :: groupHandle
  integer, intent(in) :: ph


  select case(damage_type(ph))
    case(DAMAGE_ISOBRITTLE,DAMAGE_ANISOBRITTLE,DAMAGE_ISODUCTILE,DAMAGE_ISOBRITTLE_DAMASK2)
  call HDF5_read(damageState(ph)%state0,groupHandle,'omega_damage')
  end select


end subroutine damage_restartRead


!----------------------------------------------------------------------------------------------
!< @brief writes damage sources results to HDF5 output file
!----------------------------------------------------------------------------------------------
module subroutine damage_result(group,ph)

  character(len=*), intent(in) :: group
  integer,          intent(in) :: ph


  if (damage_type(ph) /= UNDEFINED) &
    call result_closeGroup(result_addGroup(group//'damage'))

  sourceType: select case (damage_type(ph))

    case (DAMAGE_ISOBRITTLE) sourceType
      call isobrittle_result(ph,group//'damage/')

    case (DAMAGE_ANISOBRITTLE) sourceType
      call anisobrittle_result(ph,group//'damage/')

    case (DAMAGE_ISODUCTILE) sourceType
      call isoductile_result(ph,group//'damage/')

    case (DAMAGE_ISOBRITTLE_DAMASK2) sourceType
      call isobrittle_damask2_result(ph,group//'damage/')

  end select sourceType

end subroutine damage_result


!--------------------------------------------------------------------------------------------------
!> @brief Constitutive equation for calculating the rate of change of microstructure.
!--------------------------------------------------------------------------------------------------
function phase_damage_collectDotState(ph,en) result(status)

  integer, intent(in) :: &
    ph, &
    en                                                                                         !< counter in source loop
  integer(kind(STATUS_OK)) :: status


  status = STATUS_OK

  if (damageState(ph)%sizeState > 0) then

    sourceType: select case (damage_type(ph))

      case (DAMAGE_ANISOBRITTLE) sourceType
        call anisobrittle_dotState(mechanical_S(ph,en), ph,en) ! ToDo: use M_d

      case (DAMAGE_ISODUCTILE) sourceType
        call isoductile_dotState(ph,en)

    end select sourceType

    if (any(IEEE_is_NaN(damageState(ph)%dotState(:,en)))) status = STATUS_FAIL_PHASE_DAMAGE_STATE

  end if

end function phase_damage_collectDotState


!--------------------------------------------------------------------------------------------------
!> @brief Damage viscosity.
!--------------------------------------------------------------------------------------------------
module function phase_mu_phi(co,ce) result(mu)

  integer, intent(in) :: co, ce
  real(pREAL) :: mu


  mu = param(material_ID_phase(co,ce))%mu

end function phase_mu_phi


!--------------------------------------------------------------------------------------------------
!> @brief Damage conductivity/diffusivity in reference configuration.
!--------------------------------------------------------------------------------------------------
module function phase_K_phi(co,ce) result(K)

  integer, intent(in) :: co, ce
  real(pREAL), dimension(3,3) :: K


  K = crystallite_push33ToRef(co,ce,param(material_ID_phase(co,ce))%l_c**2*math_I3)

end function phase_K_phi


!--------------------------------------------------------------------------------------------------
!> @brief for constitutive models having an instantaneous change of state
!> will return false if delta state is not needed/supported by the constitutive model
!--------------------------------------------------------------------------------------------------
function phase_damage_deltaState(Fe, ph, en) result(status)

  integer, intent(in) :: &
    ph, &
    en
  real(pREAL),   intent(in), dimension(3,3) :: &
    Fe                                                                                              !< elastic deformation gradient

  integer :: &
    myOffset, &
    mySize
  integer(kind(STATUS_OK)) :: status


  status = STATUS_OK

  if (damageState(ph)%sizeState == 0) return

   sourceType: select case (damage_type(ph))

    case (DAMAGE_ISOBRITTLE) sourceType
      call isobrittle_deltaState(phase_homogenizedC66(ph,en), Fe, ph,en)
      if (any(IEEE_is_NaN(damageState(ph)%deltaState(:,en)))) status = STATUS_FAIL_PHASE_DAMAGE_DELTASTATE
      if (status == STATUS_OK) then
        myOffset = damageState(ph)%offsetDeltaState
        mySize   = damageState(ph)%sizeDeltaState
        damageState(ph)%state(myOffset + 1: myOffset + mySize,en) = &
        damageState(ph)%state(myOffset + 1: myOffset + mySize,en) + damageState(ph)%deltaState(1:mySize,en)
      end if

    case (DAMAGE_ISOBRITTLE_DAMASK2) sourceType
      call isobrittle_damask2_deltaState(phase_homogenizedC66(ph,en), Fe, ph,en)
      if (any(IEEE_is_NaN(damageState(ph)%deltaState(:,en)))) status = STATUS_FAIL_PHASE_DAMAGE_DELTASTATE
      if (status == STATUS_OK) then
        myOffset = damageState(ph)%offsetDeltaState
        mySize   = damageState(ph)%sizeDeltaState
        damageState(ph)%state(myOffset + 1: myOffset + mySize,en) = &
        damageState(ph)%state(myOffset + 1: myOffset + mySize,en) + damageState(ph)%deltaState(1:mySize,en)
      end if

  end select sourceType


end function phase_damage_deltaState


!--------------------------------------------------------------------------------------------------
!> @brief Check if a source mechanism is active or not.
!--------------------------------------------------------------------------------------------------
function source_active(source_label)  result(active_source)

  character(len=*), intent(in)         :: source_label                                              !< name of source mechanism
  logical, dimension(:), allocatable  :: active_source

  type(tDict), pointer :: &
    phases, &
    phase, &
    src
  integer :: ph


  phases => config_material%get_dict('phase')
  allocate(active_source(size(phases)))
  do ph = 1, size(phases)
    phase => phases%get_dict(ph)
    src => phase%get_dict('damage',defaultVal=emptyDict)
    active_source(ph) = src%get_asStr('type',defaultVal = 'x') == source_label
  end do


end function source_active


!----------------------------------------------------------------------------------------------
!< @brief Set damage parameter
!----------------------------------------------------------------------------------------------
module subroutine phase_set_phi(phi,co,ce)

  real(pREAL), intent(in) :: phi
  integer, intent(in) :: ce, co


  current(material_ID_phase(co,ce))%phi(material_entry_phase(co,ce)) = phi

end subroutine phase_set_phi


!--------------------------------------------------------------------------------------------------
!> @brief Stiffness degradation g(phi) = (1-k_res) phi**2 + k_res (k_res: residual stiffness fraction of
!> the phase, default 0, which gives the original phi**2 exactly).
!--------------------------------------------------------------------------------------------------
function damage_g(ph,en) result(g)

  integer, intent(in) :: ph, en
  real(pREAL) :: g


  g = (1.0_pREAL-param(ph)%k_res)*damage_phi(ph,en)**2 + param(ph)%k_res

end function damage_g


!--------------------------------------------------------------------------------------------------
!> @brief Return the damage phase field (phi) of the given entry.
!--------------------------------------------------------------------------------------------------
module function damage_phi(ph,en) result(phi)

  integer, intent(in) :: ph, en
  real(pREAL) :: phi


  phi = current(ph)%phi(en)

end function damage_phi



!--------------------------------------------------------------------------------------------------
!> @brief Forward data after successful increment.
!--------------------------------------------------------------------------------------------------
module subroutine damage_forward()

  integer :: ph


  do ph = 1, size(damageState)
    if (damageState(ph)%sizeState > 0) &
      damageState(ph)%state0 = damageState(ph)%state
  end do

end subroutine damage_forward


end submodule damage
