! SPDX-License-Identifier: AGPL-3.0-or-later
!--------------------------------------------------------------------------------------------------
!> @brief Isotropic brittle damage source reproducing DAMASK 2.0.2 `source_damage_isoBrittle`.
!> @details DAMASK 2.0.2 (src/source_damage_isoBrittle.f90) defines, per constituent,
!>
!>     r        = 2 * (eps : C : eps) / W_crit,  eps = 0.5*(Fe^T Fe - I), C undegraded (lattice)
!>     state    = max(r, state at start of the increment)                 (history variable)
!>     dphi/dt  = (1 - phi)**(N - 1) - phi * state                         (local source)
!>
!> which differs from the stock DAMASK 3 `isobrittle` (r = 0.5 eps:C:eps / W_crit, f = 1 - 2 phi r,
!> no exponent N). Keys: `type: isobrittle_damask2`, `W_crit` (Pa = J/m^3; DAMASK2
!> `isobrittle_criticalstrainenergy`), `N` (DAMASK2 `isobrittle_n`), optional `atol_phi`
!> (DAMASK2 `isobrittle_atol`). Stiffness degradation C*phi**2 as DAMASK2
!> `(stiffness_degradation) damage`. Intended for use with `solver: {damage: local}`
!> (grid_damage_local.f90, the DAMASK2 `damage local` update).
!> Optional onset threshold `W_0` (Pa = J/m^3, default 0): r = <2 psi_drive - W_0>_+ / W_crit, so the material is
!> undamaged (phi = 1 is the local equilibrium) until 2 psi_drive exceeds W_0 (elastic stage, as in AT1-type
!> phase-field models); W_0 = 0 reproduces the original law exactly.
!> eps : C : eps is the full tensor contraction, evaluated in Voigt notation with engineering
!> shear strains (math_33toVoigt6_strain), identical to DAMASK2's Mandel-Mandel product.
!--------------------------------------------------------------------------------------------------
submodule(phase:damage) isobrittle_damask2

  type :: tParameters
    real(pREAL) :: &
      W_crit, &                                                                                     !< critical elastic strain energy density
      W_0, &                                                                                        !< onset threshold of 2 psi_drive (default 0)
      N                                                                                             !< exponent of the (1-phi) term
    integer :: &
      split = 0                                                                                     !< 0 none, 1 volumetric-deviatoric (Amor 2009), 2 spectral (Miehe 2010)
    character(len=pSTRLEN), allocatable, dimension(:) :: &
      output
  end type tParameters

  type :: tIsobrittleDamask2State
    real(pREAL), pointer, dimension(:) :: &
      r_W                                                                                           !< 2 eps:C:eps / W_crit, history maximum
  end type tIsobrittleDamask2State

  type(tParameters), allocatable, dimension(:) :: param
  type(tIsobrittleDamask2State), allocatable, dimension(:) :: &
    deltaState, &
    state

contains


module function isobrittle_damask2_init() result(mySources)

  logical, dimension(:), allocatable :: mySources

  type(tDict), pointer :: &
    phases, &
    phase, &
    src
  integer :: Nmembers,ph
  character(len=:), allocatable :: &
    refs, &
    extmsg


  mySources = source_active('isobrittle_damask2')
  if (count(mySources) == 0) return

  print'(/,1x,a)', '<<<+-  phase:damage:isobrittle_damask2 init  -+>>>'
  print'(/,1x,a)', 'DAMASK 2.0.2 source_damage_isoBrittle: f = (1-phi)**(N-1) - phi*2*eps:C:eps/W_crit'
  print'(/,1x,a,1x,i0)', '# phases:',count(mySources); flush(IO_STDOUT)

  phases => config_material%get_dict('phase')
  allocate(param(size(phases)))
  allocate(state(size(phases)))
  allocate(deltaState(size(phases)))
  extmsg = ''

  do ph = 1, size(phases)
    if (mySources(ph)) then
      phase => phases%get_dict(ph)
      src => phase%get_dict('damage')

      associate(prm => param(ph), dlt => deltaState(ph), stt => state(ph))

        prm%W_crit = src%get_asReal('W_crit')
        prm%N      = src%get_asReal('N')
        prm%W_0    = src%get_asReal('W_0',defaultVal=0.0_pREAL)
        if (prm%W_0 > 0.0_pREAL) print'(1x,a,es12.4,a)', 'onset threshold W_0 =',prm%W_0,' J/m^3: r_W = <2 psi_drive - W_0>+ / W_crit'
        select case (src%get_asStr('split',defaultVal='none'))
          case ('none')
            prm%split = 0
          case ('volumetric-deviatoric')
            prm%split = 1
            print'(1x,a)', 'volumetric-deviatoric split (Amor et al. 2009): driver = K<tr E>+^2 + 2G dev E:dev E,'
            print'(1x,a)', 'degradation phi**2 on the tensile volumetric and the deviatoric parts only; isotropic C assumed'
          case ('spectral')
            prm%split = 2
            print'(1x,a)', 'spectral split (Miehe et al. 2010): driver = lambda<tr E>+^2 + 2mu sum<E_i>+^2,'
            print'(1x,a)', 'degradation phi**2 on the tensile volumetric and tensile principal parts only; isotropic C assumed'
          case default
            extmsg = trim(extmsg)//' split'
        end select

        print'(/,1x,a,1x,i0,a)', 'phase',ph,': '//phases%key(ph)
        refs = config_listReferences(src,indent=3)
        if (len(refs) > 0) print'(/,1x,a)', refs

#if defined (__GFORTRAN__)
        prm%output = output_as1dStr(src)
#else
        prm%output = src%get_as1dStr('output',defaultVal=emptyStrArray)
#endif

        if (prm%W_crit <= 0.0_pREAL) extmsg = trim(extmsg)//' W_crit'
        if (prm%N < 1.0_pREAL)       extmsg = trim(extmsg)//' N'
        if (prm%W_0 < 0.0_pREAL)     extmsg = trim(extmsg)//' W_0'

        Nmembers = count(material_ID_phase==ph)
        call phase_allocateState(damageState(ph),Nmembers,1,0,1)
        damageState(ph)%atol = src%get_asReal('atol_phi',defaultVal=1.0e-3_pREAL)
        if (any(damageState(ph)%atol < 0.0_pREAL)) extmsg = trim(extmsg)//' atol_phi'

        stt%r_W => damageState(ph)%state(1,:)
        dlt%r_W => damageState(ph)%deltaState(1,:)

      end associate

      if (extmsg /= '') call IO_error(211,ext_msg=trim(extmsg)//'(damage_isobrittle_damask2)')
    end if

  end do

end function isobrittle_damask2_init


!--------------------------------------------------------------------------------------------------
!> @brief History update: state = max(<2 eps:C:eps - W_0>+/W_crit, state at start of increment).
!--------------------------------------------------------------------------------------------------
module subroutine isobrittle_damask2_deltaState(C, Fe, ph,en)

  integer, intent(in) :: ph,en
  real(pREAL),  intent(in), dimension(3,3) :: &
    Fe
  real(pREAL),  intent(in), dimension(6,6) :: &
    C

  real(pREAL), dimension(6) :: &
    epsilon
  real(pREAL), dimension(3,3) :: &
    E, E_dev
  real(pREAL), dimension(3) :: &
    E_i
  real(pREAL) :: &
    d, r_W, K, G, trE


  E = 0.5_pREAL*(matmul(transpose(Fe),Fe)-math_I3)
  epsilon = math_33toVoigt6_strain(E)

  associate(prm => param(ph), stt => state(ph), dlt => deltaState(ph))

    if (prm%split == 1) then
      K = (C(1,1)+2.0_pREAL*C(1,2))/3.0_pREAL
      G = C(4,4)
      trE = math_trace33(E)
      E_dev = E - trE/3.0_pREAL*math_I3
      d = 2.0_pREAL*(K*max(trE,0.0_pREAL)**2 + 2.0_pREAL*G*sum(E_dev*E_dev))                      ! eps:C:eps = K trE^2 + 2G dev:dev (isotropic); compressive volumetric part removed
    elseif (prm%split == 2) then
      trE = math_trace33(E)
      E_i = math_eigvalsh33(E)
      d = 2.0_pREAL*(C(1,2)*max(trE,0.0_pREAL)**2 &
                   + 2.0_pREAL*C(4,4)*sum(max(E_i,0.0_pREAL)**2))                                  ! eps:C:eps = lambda trE^2 + 2mu sum E_i^2 (isotropic); compressive parts removed
    else
      d = 2.0_pREAL*dot_product(epsilon,matmul(C,epsilon))
    end if
    r_W = max(d - prm%W_0, 0.0_pREAL)/prm%W_crit                                                    ! onset threshold; W_0 = 0: d/W_crit exactly (d >= 0)
    dlt%r_W(en) = max(r_W, damageState(ph)%state0(1,en)) - stt%r_W(en)

  end associate

end subroutine isobrittle_damask2_deltaState


!--------------------------------------------------------------------------------------------------
!> @brief Local source f(phi) = (1-phi)**(N-1) - phi*r_W (DAMASK2 getRateAndItsTangent).
!--------------------------------------------------------------------------------------------------
module function isobrittle_damask2_f_phi(phi,ph,en) result(f)

  real(pREAL), intent(in) :: phi
  integer,     intent(in) :: ph,en
  real(pREAL) :: f


  f = max(0.0_pREAL,1.0_pREAL - phi)**(param(ph)%N - 1.0_pREAL) &
    - phi*damageState(ph)%state(1,en)

end function isobrittle_damask2_f_phi


!--------------------------------------------------------------------------------------------------
!> @brief Split mode of the phase: 0 none, 1 volumetric-deviatoric, 2 spectral.
!--------------------------------------------------------------------------------------------------
module function isobrittle_damask2_split(ph) result(split)

  integer, intent(in) :: ph
  integer :: split


  split = param(ph)%split

end function isobrittle_damask2_split


module subroutine isobrittle_damask2_result(phase,group)

  integer,          intent(in) :: phase
  character(len=*), intent(in) :: group

  integer :: o


  associate(prm => param(phase), stt => damageState(phase)%state)

    outputsLoop: do o = 1,size(prm%output)
      select case(trim(prm%output(o)))
        case ('r_W')
          call result_writeDataset(stt,group,trim(prm%output(o)), &
                                   'DAMASK2 isoBrittle driving force 2 eps:C:eps/W_crit (history maximum)','-')
      end select
    end do outputsLoop

  end associate

end subroutine isobrittle_damask2_result

end submodule isobrittle_damask2
