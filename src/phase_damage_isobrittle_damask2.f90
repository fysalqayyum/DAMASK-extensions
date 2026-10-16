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
!> eps : C : eps is the full tensor contraction, evaluated in Voigt notation with engineering
!> shear strains (math_33toVoigt6_strain), identical to DAMASK2's Mandel-Mandel product.
!--------------------------------------------------------------------------------------------------
submodule(phase:damage) isobrittle_damask2

  type :: tParameters
    real(pREAL) :: &
      W_crit, &                                                                                     !< critical elastic strain energy density
      N                                                                                             !< exponent of the (1-phi) term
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
!> @brief History update: state = max(2 eps:C:eps/W_crit, state at start of increment).
!--------------------------------------------------------------------------------------------------
module subroutine isobrittle_damask2_deltaState(C, Fe, ph,en)

  integer, intent(in) :: ph,en
  real(pREAL),  intent(in), dimension(3,3) :: &
    Fe
  real(pREAL),  intent(in), dimension(6,6) :: &
    C

  real(pREAL), dimension(6) :: &
    epsilon
  real(pREAL) :: &
    r_W


  epsilon = math_33toVoigt6_strain(0.5_pREAL*(matmul(transpose(Fe),Fe)-math_I3))

  associate(prm => param(ph), stt => state(ph), dlt => deltaState(ph))

    r_W = 2.0_pREAL*dot_product(epsilon,matmul(C,epsilon))/prm%W_crit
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
