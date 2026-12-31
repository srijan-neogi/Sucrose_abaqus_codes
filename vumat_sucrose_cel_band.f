!***********************************************************************
!
! User material subroutine (VUMAT) for the thermoviscoplastic behavior
!  of sucrose under shock loading, with an embedded sub-grid shear band.
!  This VUMAT is for use with three-dimensional Eulerian elements
!  (EC3D8R) in Abaqus/Explicit. It is not for use in plane stress,
!  plane strain, or axisymmetric analyses.
!
! Srijan Neogi, Dec 2026
!
!***********************************************************************
! Model:
!***********************************************************************
!
!     The bulk model follows Malhotra et al. (2022), J. Mech. Phys.
!     Solids 159, 104624. Equation numbers such as (D.3) refer to the
!     appendices of that paper.
!
!       Pressure     -- logarithmic equation of state with a
!                         Mie-Gruneisen thermal pressure
!       Strength     -- Johnson-Cook viscoplasticity
!       Melting      -- Simon-Glatzel melt temperature
!       Melt         -- Newtonian liquid with a viscosity that depends
!                         on temperature and pressure
!
!     Shear band. An element of size h deforms homogeneously until its
!     flow stress starts to fall. After that, all plastic flow is
!     carried by a band of physical width w, which fills a fraction
!     f_band = w/h of the element. The band and the rest of the element
!     carry the same stress. The band is hotter than the element
!     average by dTheta and loses heat to the rest of the element by
!     conduction. The orientation of the band is not tracked.
!
!     Time integration. The plastic strain increment is found with a
!     backward-Euler (radial-return) update. All other quantities are
!     updated explicitly.
!
!     Notation. The suffix _t denotes the start of the increment and
!     the suffix _tau denotes the end of the increment.
!
!***********************************************************************
! Usage:
!***********************************************************************
!
!     Units: any consistent set. The simulations in the paper used mm,
!     GPa, microseconds, mg, J, and K.
!
!     Material Properties Vector (*user material, constants = 43 or 44)
!     --------------------------------------------------------------
!     Equation of state
!
!       G         = props(1)  ! Shear modulus
!       K0        = props(2)  ! Isothermal bulk modulus at theta0
!       K0p       = props(3)  ! Pressure derivative of K0
!       Gamma0    = props(4)  ! Gruneisen parameter
!       rho0      = props(5)  ! Reference density (same as *density)
!       theta0    = props(6)  ! Reference temperature
!       a1        = props(7)  ! Thermal pressure coefficient (D.3)
!       a2        = props(8)  ! Thermal pressure coefficient (D.3)
!       a3        = props(9)  ! Thermal pressure coefficient (D.3)
!       c0        = props(10) ! Specific heat coefficient (D.10)
!       c1        = props(11) ! Specific heat coefficient (D.10)
!       c2        = props(12) ! Specific heat coefficient (D.10)
!       c3        = props(13) ! Specific heat coefficient (D.10)
!
!     Johnson-Cook strength
!
!       A         = props(14) ! Initial yield strength
!       B         = props(15) ! Hardening coefficient
!       n         = props(16) ! Hardening exponent
!       C         = props(17) ! Rate sensitivity
!       eps0_dot  = props(18) ! Reference plastic strain rate
!       m         = props(19) ! Thermal softening exponent
!
!     Simon-Glatzel melt temperature
!
!       thetaM0   = props(20) ! Melt temperature at P_ref
!       P_ref     = props(21) ! Reference pressure
!       P_i       = props(22) ! Pressure scale
!       d         = props(23) ! Exponent
!
!     Thermal and rate parameters
!
!       theta_ref = props(24) ! Johnson-Cook reference temperature
!       epsL_dot  = props(25) ! Limiting plastic strain rate (D.8)
!       beta      = props(26) ! Taylor-Quinney fraction
!       thermFlag = props(27) ! 1: adiabatic, temperature is updated
!                             !    here and stored in statev(4)
!                             ! 0: temperature is taken from a coupled
!                             !    temperature-displacement step. Use
!                             !    *inelastic heat fraction = 1.0
!       theta_ini = props(28) ! Initial temperature (thermFlag = 1)
!
!     Numerical options
!
!       mu_const  = props(29) ! Constant melt viscosity, used only when
!                             !    mu_inf = 0
!       P_cut     = props(30) ! Tensile pressure cutoff, 0: none
!       JFlag     = props(31) ! 1: J is computed from the density
!                             ! 0: J is integrated from strainInc
!
!     Shear band
!
!       w         = props(32) ! Band width, 0: no band
!       k_cond    = props(33) ! Thermal conductivity, 0: adiabatic band
!       eps_on    = props(34) ! Minimum plastic strain for onset. It
!                             !    must exceed the plastic strain left
!                             !    by the incident shock
!       epsOn_dot = props(35) ! Minimum plastic strain rate for onset
!
!     Melt viscosity
!
!       mu_inf    = props(36) ! High-temperature viscosity, 0: use
!                             !    mu_const
!       B_v       = props(37) ! Activation temperature
!       thetaV0   = props(38) ! Divergence temperature at zero pressure
!       P_v       = props(39) ! Pressure scale for the divergence
!                             !    temperature, 0: no pressure shift
!       d_v       = props(40) ! Exponent for the divergence temperature
!       alpha_v   = props(41) ! Barus pressure coefficient, 0: none
!       mu_max    = props(42) ! Upper limit on the viscosity
!       meltFlag  = props(43) ! 1: strength softens toward the viscous
!                             !    stress of the melt (used in the
!                             !    paper, needs a viscosity)
!                             ! 0: strength falls to zero at melt
!       theta_max = props(44) ! Optional temperature cap, 0: none
!
!     State Variables (*depvar 18)
!     --------------------------------------------------------------
!     Quantities are averages over the element unless noted.
!
!     statev(1)  = epsp      -- equivalent plastic strain
!     statev(2)  = epsp_dot  -- equivalent plastic strain rate
!     statev(3)  = lnJ       -- logarithm of the volume ratio
!     statev(4)  = theta     -- temperature
!     statev(5)  = thetaM    -- melt temperature
!     statev(6)  = thetaHat  -- homologous temperature (of the band
!                                 when a band is present)
!     statev(7)  = sigmaBar  -- equivalent Mandel stress
!     statev(8)  = P         -- pressure
!     statev(9)  = Qe        -- thermoelastic heat per unit volume
!     statev(10) = Qp        -- plastic heat per unit volume
!     statev(11) = cv        -- specific heat
!     statev(12) = nIter     -- Newton iterations in the increment
!     statev(13) = xi        -- band indicator, 0: no band, 1: band
!     statev(14) = xi*epsB   -- xi times the band hardening strain
!     statev(15) = xi*dTheta -- xi times the band temperature excess
!     statev(16) = thetaB    -- band temperature
!     statev(17) = epsB_dot  -- band plastic strain rate
!     statev(18) = epsH      -- hardening strain, equal to epsp until
!                                 the material melts, then reset to zero
!
!     Abaqus averages the state variables over volume when material
!     moves between Eulerian elements. The band strain and temperature
!     are therefore stored as products with xi, so that the averaging
!     conserves the heat in the band. An element is treated as banded
!     when xi >= 1/2.
!
!***********************************************************************
      subroutine vumat(
      ! Read only (unmodifiable) variables -
     +  nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal,
     +  stepTime, totalTime, dt, cmname, coordMp, charLength,
     +  props, density, strainInc, relSpinInc,
     +  tempOld, stretchOld, defgradOld, fieldOld,
     +  stressOld, stateOld, enerInternOld, enerInelasOld,
     +  tempNew, stretchNew, defgradNew, fieldNew,
      ! Write only (modifiable) variables -
     +  stressNew, stateNew, enerInternNew, enerInelasNew )
      !
      include 'vaba_param.inc'
      !
      dimension props(nprops), density(nblock), coordMp(nblock,*),
     +  charLength(nblock), strainInc(nblock,ndir+nshr),
     +  relSpinInc(nblock,nshr), tempOld(nblock),
     +  stretchOld(nblock,ndir+nshr),
     +  defgradOld(nblock,ndir+nshr+nshr),
     +  fieldOld(nblock,nfieldv), stressOld(nblock,ndir+nshr),
     +  stateOld(nblock,nstatev), enerInternOld(nblock),
     +  enerInelasOld(nblock), tempNew(nblock),
     +  stretchNew(nblock,ndir+nshr),
     +  defgradNew(nblock,ndir+nshr+nshr),
     +  fieldNew(nblock,nfieldv),
     +  stressNew(nblock,ndir+nshr), stateNew(nblock,nstatev),
     +  enerInternNew(nblock), enerInelasNew(nblock)
      !
      character*80 cmname
      !
      ! Variables defined and used in the VUMAT
      !
      integer i,km,nsv
      parameter(nsv=18)
      !
      real*8 properties(44),dtime,dE(3,3),T_t(3,3),T_tau(3,3),
     +  statev_t(nsv),statev_tau(nsv),h,rho,theta_abq,trdE,dwork,
     +  dheat,G,K0
      !
      real*8 zero,two,third,half
      parameter(zero=0.d0,two=2.d0,third=1.d0/3.d0,half=1.d0/2.d0)


      ! Check the element type and the number of state variables
      !
      if ((ndir.ne.3).or.(nshr.ne.3)) then
        write(*,*) 'VUMAT error: use three-dimensional elements'
        call xplb_exit
      end if
      if (nstatev.lt.nsv) then
        write(*,*) 'VUMAT error: *depvar must be at least 18'
        call xplb_exit
      end if


      ! Initialization. Optional properties that are not given in the
      !   input file are set to zero.
      !
      properties = zero
      do i = 1,min(nprops,44)
        properties(i) = props(i)
      end do
      dtime = dt


      ! Begin the loop over integration points in nblock
      !
      do km = 1,nblock
        !
        ! Copy the strain increment and the old stress into dE and T_t,
        !   respectively. Abaqus stores the components in the order
        !   11, 22, 33, 12, 23, 31, with tensor shear strains.
        !
        dE(1,1) = strainInc(km,1)
        dE(2,2) = strainInc(km,2)
        dE(3,3) = strainInc(km,3)
        dE(1,2) = strainInc(km,4)
        dE(2,3) = strainInc(km,5)
        dE(3,1) = strainInc(km,6)
        dE(2,1) = dE(1,2)
        dE(3,2) = dE(2,3)
        dE(1,3) = dE(3,1)
        !
        T_t(1,1) = stressOld(km,1)
        T_t(2,2) = stressOld(km,2)
        T_t(3,3) = stressOld(km,3)
        T_t(1,2) = stressOld(km,4)
        T_t(2,3) = stressOld(km,5)
        T_t(3,1) = stressOld(km,6)
        T_t(2,1) = T_t(1,2)
        T_t(3,2) = T_t(2,3)
        T_t(1,3) = T_t(3,1)


        if ((stepTime.eq.zero).and.(totalTime.eq.zero)) then
          !
          ! This is a dummy step, in which Abaqus estimates the wave
          !   speeds. Return the linear elastic stress and leave the
          !   state variables and energies unchanged.
          !
          G  = properties(1)
          K0 = properties(2)
          trdE = dE(1,1) + dE(2,2) + dE(3,3)
          T_tau = T_t + two*G*dE
          do i = 1,3
            T_tau(i,i) = T_t(i,i) + two*G*(dE(i,i) - third*trdE)
     +                    + K0*trdE
          end do
          !
          do i = 1,nstatev
            stateNew(km,i) = stateOld(km,i)
          end do
          !
        else
          !
          !@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
          !
          ! Perform the constitutive update
          !
          do i = 1,nsv
            statev_t(i) = stateOld(km,i)
          end do
          h = charLength(km)
          rho = density(km)
          theta_abq = tempNew(km)
          !
          call sucrose(properties,dtime,h,rho,theta_abq,dE,T_t,
     +                 statev_t,T_tau,statev_tau,dheat)
          !
          do i = 1,nsv
            stateNew(km,i) = statev_tau(i)
          end do
          !
          !@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@


          ! Update the energies per unit mass
          !
          dwork = half*(T_t(1,1) + T_tau(1,1))*dE(1,1)
     +          + half*(T_t(2,2) + T_tau(2,2))*dE(2,2)
     +          + half*(T_t(3,3) + T_tau(3,3))*dE(3,3)
     +          + (T_t(1,2) + T_tau(1,2))*dE(1,2)
     +          + (T_t(2,3) + T_tau(2,3))*dE(2,3)
     +          + (T_t(3,1) + T_tau(3,1))*dE(3,1)
          !
          enerInternNew(km) = enerInternOld(km) + dwork/rho
          enerInelasNew(km) = enerInelasOld(km) + dheat/rho
          !
        end if


        ! Update the stress
        !
        stressNew(km,1) = T_tau(1,1)
        stressNew(km,2) = T_tau(2,2)
        stressNew(km,3) = T_tau(3,3)
        stressNew(km,4) = T_tau(1,2)
        stressNew(km,5) = T_tau(2,3)
        stressNew(km,6) = T_tau(3,1)


      end do


      return
      end subroutine vumat

!***********************************************************************
!     Material subroutines
!***********************************************************************

      subroutine sucrose(
     +        ! Inputs
     +        props,dtime,h,rho,theta_abq,dE,T_t,statev_t,
     +        ! Outputs
     +        T_tau,statev_tau,dheat)
      !
      ! This subroutine performs the constitutive update at one
      !  integration point. The output dheat is the heat per unit
      !  volume that is passed to Abaqus as inelastic energy.
      !
      implicit none
      !
      integer i,thermFlag,JFlag,nIter
      logical banded
      !
      real*8 props(44),dtime,h,rho,theta_abq,dE(3,3),T_t(3,3),
     +  statev_t(18),T_tau(3,3),statev_tau(18),dheat
      !
      ! Material properties
      !
      real*8 G,Gamma0,rho0,C,eps0_dot,theta_ref,beta,theta_ini,
     +  P_cut,w,k_cond,eps_on,epsOn_dot,theta_max
      !
      ! Kinematics and stress
      !
      real*8 trdE,lnJ_mid,lnJ_t,lnJ_tau,J_t,J_tau,P_t,P,M0_t(3,3),
     +  M0_tr(3,3),M0_tau(3,3),sigmaBar_tr,sigmaBar_t,sigmaBar,ratio
      !
      ! Plastic strain
      !
      real*8 epsp_t,epsp_tau,epspDot_t,epspDot_tau,depsp,epsH_t,
     +  epsH_tau,epsB,epsBDot,depsB,rate_t,rate_tau
      !
      ! Temperature and heat
      !
      real*8 theta_t,theta_tau,thetaM,thetaHat,thetaHatB,thetaB,
     +  dTheta,cv,dQe,dQp,dQb,mu,tau_cond,cooling
      !
      ! Band
      !
      real*8 xi_t,xi_tau,f_band,f_flow
      !
      real*8 zero,one,two,third,half,onep5,small,pi
      parameter(zero=0.d0,one=1.d0,two=2.d0,third=1.d0/3.d0,
     +  half=1.d0/2.d0,onep5=1.5d0,small=1.d-30,
     +  pi=3.14159265358979d0)


      ! Obtain material properties
      !
      G         = props(1)  ! Shear modulus
      Gamma0    = props(4)  ! Gruneisen parameter
      rho0      = props(5)  ! Reference density
      C         = props(17) ! Rate sensitivity
      eps0_dot  = props(18) ! Reference plastic strain rate
      theta_ref = props(24) ! Johnson-Cook reference temperature
      beta      = props(26) ! Taylor-Quinney fraction
      thermFlag = nint(props(27)) ! Temperature option
      theta_ini = props(28) ! Initial temperature
      P_cut     = props(30) ! Tensile pressure cutoff
      JFlag     = nint(props(31)) ! Volume ratio option
      w         = props(32) ! Band width
      k_cond    = props(33) ! Thermal conductivity
      eps_on    = props(34) ! Minimum plastic strain for onset
      epsOn_dot = props(35) ! Minimum plastic strain rate for onset
      theta_max = props(44) ! Temperature cap


      ! Obtain the state variables at the start of the increment
      !
      epsp_t     = statev_t(1)
      epspDot_t  = statev_t(2)
      sigmaBar_t = statev_t(7)
      xi_t       = statev_t(13)
      epsH_t     = statev_t(18)


      ! Compute the volume ratio. The density supplied by Abaqus is the
      !   value at the middle of the increment.
      !
      trdE = dE(1,1) + dE(2,2) + dE(3,3)
      if ((JFlag.eq.1).and.(rho.gt.small)) then
        lnJ_mid = dlog(rho0/rho)
        lnJ_t   = lnJ_mid - half*trdE
        lnJ_tau = lnJ_mid + half*trdE
      else
        lnJ_t   = statev_t(3)
        lnJ_tau = lnJ_t + trdE
      end if
      J_t   = dexp(lnJ_t)
      J_tau = dexp(lnJ_tau)


      ! Compute the trial Mandel stress deviator, assuming that the
      !   increment is elastic, and its equivalent stress
      !
      P_t = -third*(T_t(1,1) + T_t(2,2) + T_t(3,3))
      M0_t = J_t*T_t
      M0_tr = M0_t + two*G*dE
      do i = 1,3
        M0_t(i,i)  = J_t*(T_t(i,i) + P_t)
        M0_tr(i,i) = M0_t(i,i) + two*G*(dE(i,i) - third*trdE)
      end do
      !
      sigmaBar_tr = dsqrt(onep5*(M0_tr(1,1)**2 + M0_tr(2,2)**2
     +               + M0_tr(3,3)**2 + two*(M0_tr(1,2)**2
     +               + M0_tr(2,3)**2 + M0_tr(3,1)**2)))


      ! Obtain the temperature of the element
      !
      if (thermFlag.eq.1) then
        theta_t = statev_t(4)
        if (theta_t.le.zero) theta_t = theta_ini
      else
        theta_t = theta_abq
      end if


      ! Obtain the state of the band. Without a band, the band
      !   variables are equal to those of the element, and the flowing
      !   fraction of the element is one.
      !
      f_band = zero
      if ((w.gt.zero).and.(h.gt.small)) f_band = w/h
      banded = (f_band.gt.zero).and.(f_band.lt.one)
     +          .and.(xi_t.ge.half)
      !
      if (banded) then
        f_flow = f_band
        epsB   = statev_t(14)/xi_t
        dTheta = dmax1(statev_t(15)/xi_t,zero)
      else
        f_flow = one
        epsB   = epsH_t
        dTheta = zero
      end if
      !
      if (theta_max.gt.zero) then
        theta_t = dmin1(theta_t,theta_max)
        if (theta_t + dTheta.gt.theta_max) dTheta = theta_max - theta_t
      end if
      thetaB = theta_t + dTheta


      ! Compute the pressure
      !
      call pressure_fun(props,J_tau,lnJ_tau,theta_t,P)
      if ((P_cut.gt.zero).and.(P.lt.-P_cut)) P = -P_cut


      ! Compute the melt temperature and the homologous temperatures of
      !   the element and of the band
      !
      call melt_fun(props,P,thetaM)
      if (thetaM - theta_ref.gt.small) then
        thetaHat  = (theta_t - theta_ref)/(thetaM - theta_ref)
        thetaHatB = (thetaB - theta_ref)/(thetaM - theta_ref)
      else
        thetaHat  = one
        thetaHatB = one
      end if
      thetaHat  = dmax1(thetaHat,zero)
      thetaHatB = dmax1(thetaHatB,zero)


      ! Compute the plastic strain increment in the flowing material,
      !   depsB, and its average over the element, depsp
      !
      call viscosity_fun(props,thetaB,thetaM,P,mu)
      call plasticInc(props,dtime,sigmaBar_tr,epsB,thetaHatB,mu,
     +                f_flow,depsB,nIter)
      depsp = f_flow*depsB


      ! Return the trial stress radially and compute the Cauchy
      !   stress (D.4)
      !
      sigmaBar = dmax1(sigmaBar_tr - 3.d0*G*f_flow*depsB,zero)
      if (sigmaBar_tr.gt.small) then
        ratio = sigmaBar/sigmaBar_tr
      else
        ratio = one
      end if
      !
      M0_tau = ratio*M0_tr
      T_tau = M0_tau/J_tau
      do i = 1,3
        T_tau(i,i) = M0_tau(i,i)/J_tau - P
      end do


      ! Update the plastic strain and the plastic strain rate. The
      !   hardening strain is reset to zero when the material melts.
      !
      epsp_tau = epsp_t + depsp
      epsH_tau = epsH_t + depsp
      if (thetaHat.ge.one) epsH_tau = zero
      !
      if (dtime.gt.zero) then
        epspDot_tau = depsp/dtime
        epsBDot     = depsB/dtime
      else
        epspDot_tau = zero
        epsBDot     = zero
      end if


      ! Compute the heat per unit volume (D.10, D.11). Here, dQe is the
      !   thermoelastic heat, dQb is the plastic heat in the flowing
      !   material, and dQp is its average over the element.
      !
      call cv_fun(props,J_tau,theta_t,cv)
      dQe = -theta_t*cv*(Gamma0*rho0)*(lnJ_tau - lnJ_t)
      dQb = (beta/J_tau)*sigmaBar*depsB
      dQp = f_flow*dQb


      ! Update the temperature of the element. In a coupled
      !   temperature-displacement step, Abaqus updates the temperature
      !   and needs the total heat.
      !
      theta_tau = theta_t
      if (thermFlag.eq.1) then
        if (rho*cv.gt.small) theta_tau = theta_t + (dQe + dQp)/(rho*cv)
        dheat = dQp
      else
        dheat = dQe + dQp
      end if


      if (banded) then
        !
        ! Update the temperature excess of the band. Heat is lost to
        !   the rest of the element with the time constant tau_cond.
        !
        cooling = zero
        if ((k_cond.gt.zero).and.(rho*cv.gt.small)) then
          tau_cond = w**2/(pi**2*(k_cond/(rho*cv)))
          cooling  = dtime/(tau_cond*(one - f_band))
        end if
        if (rho*cv.gt.small) then
          dTheta = (dTheta + (one - f_band)*dQb/(rho*cv))
     +              /(one + cooling)
        end if
        !
        ! Update the hardening strain of the band
        !
        epsB = epsB + depsB
        if (thetaHatB.ge.one) epsB = zero
        xi_tau = one
        !
      else
        !
        ! Check for the onset of localization. A band forms when the
        !   solid is flowing plastically and its flow stress has started
        !   to fall. The stresses are divided by the Johnson-Cook rate
        !   factor, so that a drop in stress caused only by a drop in
        !   strain rate does not count as softening.
        !
        rate_t   = one + C*dlog(dmax1(epspDot_t,eps0_dot)/eps0_dot)
        rate_tau = one + C*dlog(dmax1(epspDot_tau,eps0_dot)/eps0_dot)
        !
        xi_tau = xi_t
        if ((f_band.gt.zero).and.(f_band.lt.one)
     +       .and.(epsp_tau.ge.eps_on)
     +       .and.(epspDot_tau.ge.epsOn_dot)
     +       .and.(epspDot_tau.gt.zero)
     +       .and.(thetaHat.lt.one)
     +       .and.(sigmaBar*rate_t.lt.sigmaBar_t*rate_tau)) then
          xi_tau = one
        end if
        epsB   = epsH_tau
        dTheta = zero
        !
      end if


      ! Apply the optional temperature cap
      !
      thetaB = theta_tau + dTheta
      if (theta_max.gt.zero) then
        theta_tau = dmin1(theta_tau,theta_max)
        if (theta_tau + dTheta.gt.theta_max) then
          dTheta = dmax1(zero,theta_max - theta_tau)
        end if
        thetaB = dmin1(thetaB,theta_max)
      end if


      ! Update the state variables
      !
      statev_tau(1)  = epsp_tau
      statev_tau(2)  = epspDot_tau
      statev_tau(3)  = lnJ_tau
      statev_tau(4)  = theta_tau
      statev_tau(5)  = thetaM
      statev_tau(6)  = thetaHatB
      statev_tau(7)  = sigmaBar
      statev_tau(8)  = P
      statev_tau(9)  = statev_t(9) + dQe
      statev_tau(10) = statev_t(10) + dQp
      statev_tau(11) = cv
      statev_tau(12) = dble(nIter)
      statev_tau(13) = xi_tau
      if (xi_tau.ge.half) then
        statev_tau(14) = xi_tau*epsB
        statev_tau(15) = xi_tau*dTheta
      else
        ! Keep the small amounts carried in from neighboring elements
        statev_tau(14) = statev_t(14)
        statev_tau(15) = statev_t(15)
      end if
      statev_tau(16) = thetaB
      statev_tau(17) = epsBDot
      statev_tau(18) = epsH_tau


      return
      end subroutine sucrose

!***********************************************************************

      subroutine pressure_fun(props,J,lnJ,theta,P)
      !
      ! This subroutine computes the pressure from the logarithmic
      !  equation of state and the Mie-Gruneisen thermal pressure (D.3).
      !  The thermal pressure is zero when theta = theta0.
      !
      implicit none
      !
      real*8 props(44),J,lnJ,theta,P,K0,K0p,Gamma0,rho0,theta0,a1,a2,
     +  a3,phi,thetaS,thetaS0
      !
      real*8 one,two,half
      parameter(one=1.d0,two=2.d0,half=1.d0/2.d0)


      ! Obtain material properties
      !
      K0     = props(2) ! Isothermal bulk modulus
      K0p    = props(3) ! Pressure derivative of K0
      Gamma0 = props(4) ! Gruneisen parameter
      rho0   = props(5) ! Reference density
      theta0 = props(6) ! Reference temperature
      a1     = props(7) ! Thermal pressure coefficient
      a2     = props(8) ! Thermal pressure coefficient
      a3     = props(9) ! Thermal pressure coefficient


      ! Scale the temperatures by the volume function phi
      !
      phi     = dexp(-Gamma0*(J - one))
      thetaS  = theta/phi
      thetaS0 = theta0/phi


      ! Compute the pressure
      !
      P = -(K0/J)*lnJ*(one - half*(K0p - two)*lnJ)
     +     + (Gamma0*rho0)*phi*(a1*(thetaS - thetaS0)
     +                        + a2*(thetaS**2 - thetaS0**2)
     +                        + a3*(thetaS**3 - thetaS0**3))


      return
      end subroutine pressure_fun

!***********************************************************************

      subroutine cv_fun(props,J,theta,cv)
      !
      ! This subroutine computes the specific heat (D.10)
      !
      implicit none
      !
      real*8 props(44),J,theta,cv,Gamma0,c0,c1,c2,c3,thetaS,denom
      !
      real*8 zero,one,small
      parameter(zero=0.d0,one=1.d0,small=1.d-30)


      ! Obtain material properties
      !
      Gamma0 = props(4)  ! Gruneisen parameter
      c0     = props(10) ! Specific heat coefficient
      c1     = props(11) ! Specific heat coefficient
      c2     = props(12) ! Specific heat coefficient
      c3     = props(13) ! Specific heat coefficient


      ! Compute the specific heat
      !
      thetaS = theta/dexp(-Gamma0*(J - one))
      denom  = c0 + c1*thetaS + c2*thetaS**2 + c3*thetaS**3
      if (dabs(denom).gt.small) then
        cv = thetaS**3/denom
      else
        cv = zero
      end if


      return
      end subroutine cv_fun

!***********************************************************************

      subroutine melt_fun(props,P,thetaM)
      !
      ! This subroutine computes the Simon-Glatzel melt temperature
      !  at the pressure P (D.6)
      !
      implicit none
      !
      real*8 props(44),P,thetaM,thetaM0,P_ref,P_i,d,base
      !
      real*8 one,floor0
      parameter(one=1.d0,floor0=1.d-12)


      ! Obtain material properties
      !
      thetaM0 = props(20) ! Melt temperature at P_ref
      P_ref   = props(21) ! Reference pressure
      P_i     = props(22) ! Pressure scale
      d       = props(23) ! Exponent


      ! Compute the melt temperature. The base is kept positive when
      !   the pressure is strongly tensile.
      !
      base   = dmax1(one + (P - P_ref)/P_i,floor0)
      thetaM = thetaM0*base**(one/d)


      return
      end subroutine melt_fun

!***********************************************************************

      subroutine viscosity_fun(props,theta,thetaM,P,mu)
      !
      ! This subroutine computes the viscosity of the melt,
      !
      !   mu = mu_inf*exp(B_v/(theta - thetaV) + alpha_v*P),
      !   thetaV = thetaV0*(1 + P/P_v)**(1/d_v),
      !
      !  which is limited to mu_max
      !
      implicit none
      !
      integer meltFlag
      !
      real*8 props(44),theta,thetaM,P,mu,mu_const,mu_inf,B_v,thetaV0,
     +  P_v,d_v,alpha_v,mu_max,thetaL,thetaV,base,arg
      !
      real*8 zero,one,small,floor0
      parameter(zero=0.d0,one=1.d0,small=1.d-30,floor0=1.d-12)


      ! Obtain material properties
      !
      mu_const = props(29) ! Constant viscosity
      mu_inf   = props(36) ! High-temperature viscosity
      B_v      = props(37) ! Activation temperature
      thetaV0  = props(38) ! Divergence temperature at zero pressure
      P_v      = props(39) ! Pressure scale
      d_v      = props(40) ! Exponent
      alpha_v  = props(41) ! Barus pressure coefficient
      mu_max   = props(42) ! Upper limit on the viscosity
      meltFlag = nint(props(43)) ! Melt option


      ! Use the constant viscosity if no other is given
      !
      if (mu_inf.le.zero) then
        mu = mu_const
        return
      end if


      ! Below the melt temperature, the solid softens toward the liquid
      !   at the melting point. Use the viscosity of that liquid.
      !
      thetaL = theta
      if (meltFlag.eq.1) thetaL = dmax1(theta,thetaM)


      ! Compute the divergence temperature
      !
      thetaV = thetaV0
      if ((P_v.gt.zero).and.(d_v.gt.zero)) then
        base = dmax1(one + P/P_v,floor0)
        thetaV   = thetaV0*base**(one/d_v)
      end if


      ! Compute the viscosity
      !
      mu = mu_max
      if (thetaL - thetaV.gt.small) then
        arg = B_v/(thetaL - thetaV) + alpha_v*P
        if (arg.lt.dlog(mu_max/mu_inf)) mu = mu_inf*dexp(arg)
      end if


      return
      end subroutine viscosity_fun

!***********************************************************************

      subroutine plasticInc(
     +        ! Inputs
     +        props,dtime,sigmaBar_tr,eps_t,thetaHat,mu,f_flow,
     +        ! Outputs
     +        deps,nIter)
      !
      ! This subroutine computes the plastic strain increment, deps, in
      !  the flowing material by solving
      !
      !   sigmaBar_tr - 3*G*f_flow*deps - sigmaFlow(deps) = 0,
      !
      !  where sigmaFlow is the flow stress. The solution lies between
      !  zero and the smaller of the increment that relaxes the stress
      !  to zero and the increment at the limiting strain rate. Newton's
      !  method is used, with bisection as a safeguard.
      !
      implicit none
      !
      integer nIter,meltFlag,iter,maxit
      parameter(maxit=100)
      !
      real*8 props(44),dtime,sigmaBar_tr,eps_t,thetaHat,mu,f_flow,
     +  deps,G,A,B,n,C,eps0_dot,m,epsL_dot,G3,soft,liq,eps_0,sigmaY,
     +  arg,rateJC,x,x_low,x_high,x_max,x_new,f,dfdx
      !
      real*8 zero,one,three,half,small,argmax,tol_f,tol_x
      parameter(zero=0.d0,one=1.d0,three=3.d0,half=1.d0/2.d0,
     +  small=1.d-30,argmax=500.d0,tol_f=1.d-10,tol_x=1.d-14)


      ! Obtain material properties
      !
      G        = props(1)  ! Shear modulus
      A        = props(14) ! Initial yield strength
      B        = props(15) ! Hardening coefficient
      n        = props(16) ! Hardening exponent
      C        = props(17) ! Rate sensitivity
      eps0_dot = props(18) ! Reference plastic strain rate
      m        = props(19) ! Thermal softening exponent
      epsL_dot = props(25) ! Limiting plastic strain rate
      meltFlag = nint(props(43)) ! Melt option


      ! Return if there is no stress to relax
      !
      nIter = 0
      deps = zero
      G3 = three*G*f_flow
      if ((sigmaBar_tr.le.small).or.(dtime.le.zero)
     +     .or.(G3.le.small)) return


      ! Compute the weights of the solid strength, soft, and of the
      !   liquid stress, liq
      !
      if (thetaHat.ge.one) then
        soft = zero
      else
        soft = one - thetaHat**m
      end if
      !
      if ((meltFlag.eq.1).and.(mu.gt.zero)) then
        liq = one - soft
      else
        !
        ! The solid and the liquid are treated separately. Above melt,
        !   the increment has a closed form.
        !
        liq = zero
        if ((thetaHat.ge.one).and.(mu.gt.zero)) then
          deps = sigmaBar_tr/(G3 + three*mu/dtime)
          return
        elseif (soft.le.small) then
          deps = dmin1(epsL_dot*dtime,sigmaBar_tr/G3)
          return
        end if
      end if


      ! Compute the increment at the strain rate given by the trial
      !   stress. This is the solution if the flow is negligible, and
      !   the initial guess otherwise.
      !
      eps_0  = dmax1(eps_t,zero)
      sigmaY = (A + B*eps_0**n)*soft
      if (sigmaY.gt.zero) then
        arg = dmin1((sigmaBar_tr/sigmaY - one)/C,argmax)
      else
        arg = argmax
      end if
      rateJC = eps0_dot*dexp(arg)
      x = dtime/(one/rateJC + one/epsL_dot)
      !
      if (G3*x.le.tol_f*sigmaBar_tr) then
        deps = x
        return
      end if


      ! Set the bounds on the solution
      !
      x_max  = dmin1(sigmaBar_tr/G3,epsL_dot*dtime)
      x_low  = zero
      x_high = x_max
      if (x.ge.x_high) x = half*x_high


      ! Begin the Newton iterations
      !
      do iter = 1,maxit
        !
        nIter = iter
        call residual_fun(f,dfdx,x,dtime,sigmaBar_tr,G3,eps_0,soft,
     +                    liq,mu,A,B,n,C,eps0_dot,epsL_dot)
        !
        ! Update the bounds
        !
        if (f.gt.zero) then
          x_low = x
        else
          x_high = x
        end if
        !
        ! Check for convergence
        !
        if (dabs(f).le.tol_f*sigmaBar_tr) exit
        if (x_high - x_low.le.tol_x*x_high) exit
        !
        ! Take a Newton step. Bisect if the step leaves the bounds.
        !
        x_new = -one
        if (dfdx.lt.zero) x_new = x - f/dfdx
        if ((x_new.le.x_low).or.(x_new.ge.x_high)) then
          if (x_low.gt.zero) then
            x_new = dsqrt(x_low*x_high)
          else
            x_new = half*x_high
          end if
        end if
        x = x_new
        !
        if (iter.eq.maxit) then
          write(*,*) 'VUMAT warning: plastic increment not converged',
     +               f/sigmaBar_tr
        end if
        !
      end do
      deps = x


      return
      end subroutine plasticInc

!***********************************************************************

      subroutine residual_fun(f,dfdx,x,dtime,sigmaBar_tr,G3,eps_0,
     +                        soft,liq,mu,A,B,n,C,eps0_dot,epsL_dot)
      !
      ! This subroutine computes the residual f and its derivative with
      !  respect to the plastic strain increment x. The flow stress is
      !
      !   sigmaFlow = soft*sigmaS + liq*min(3*mu*rate,sigmaS),
      !
      !  where sigmaS is the Johnson-Cook strength without thermal
      !  softening and rate = x/dtime.
      !
      implicit none
      !
      real*8 f,dfdx,x,dtime,sigmaBar_tr,G3,eps_0,soft,liq,mu,A,B,n,C,
     +  eps0_dot,epsL_dot,rate,rateJC,denom,eps,hard,dhard,rateFac,
     +  sigmaS,dsigmaS,sigmaL
      !
      real*8 zero,one,three,epsmin,dmin
      parameter(zero=0.d0,one=1.d0,three=3.d0,epsmin=1.d-12,
     +  dmin=1.d-300)


      ! Compute the Johnson-Cook strain rate, which becomes infinite as
      !   the plastic strain rate approaches its limit (D.8)
      !
      rate   = x/dtime
      denom  = dmax1(one/rate - one/epsL_dot,dmin)
      rateJC = one/denom


      ! Compute the strength of the solid without thermal softening
      !
      eps     = dmax1(eps_0 + x,epsmin)
      hard    = A + B*eps**n
      dhard   = n*B*eps**(n - one)
      rateFac = one + C*dlog(rateJC/eps0_dot)
      sigmaS  = hard*rateFac
      dsigmaS = dhard*rateFac + hard*C*(rateJC/(rate*x))


      ! Compute the residual and its derivative
      !
      f    = sigmaBar_tr - G3*x - soft*sigmaS
      dfdx = -G3 - soft*dsigmaS
      !
      if (liq.gt.zero) then
        sigmaL = three*mu*rate
        if (sigmaL.lt.sigmaS) then
          f    = f - liq*sigmaL
          dfdx = dfdx - liq*three*mu/dtime
        else
          f    = f - liq*sigmaS
          dfdx = dfdx - liq*dsigmaS
        end if
      end if


      return
      end subroutine residual_fun

!***********************************************************************
