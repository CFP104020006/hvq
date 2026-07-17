

c The following is called by setborn when bornonly and LOevents are set
      subroutine add_threshold_terms(iorder,p,p0,vflav,thr_corr,octfrac,sngfrac)
      implicit none
c     p is the on-shell (projected) kinematics, p0 is the off-shell one      
c     iorder = 1 for Born; 2 for NLO, etc.
c     ithreshold = 0: return zero (no threshold corrections)
c     ithreshold < 0: include exact Sommerfeld factor plus delta tern
c     ithreshold = 51: add only continuum contribution
c     ithreshold = 52: add only bound states contributions
      include 'nlegborn.h'
      include 'pwhg_st.h'
      include 'pwhg_math.h'
      include 'pwhg_flg.h'
      include 'MEcoupl.inc'
c     if 2 we are called from setvirtual, if 1 from the Born
      integer iorder
      integer, parameter:: nlegs = nlegborn
      real * 8 p(0:3,nlegs), p0(0:3,nlegs), thr_corr,octfrac,sngfrac
      integer vflav(nlegs)
      real * 8 mt,mt0,s,s0,q,q0,rho,a1,a8,E,thfac,born,born0,beta,
     1     tau1, tau2, Da, tmp, as, thrscale2, k1_1, k1_8, m1,m2,
     2     smooth,e1,e2,pp1,betaeff,betanr
      real * 8, parameter:: zeta3=1.202056903159594d0
      real * 8 powheginput, dotp, coulombAlpha

      include 'keysForReweight.h'

      logical, save :: onlyColSing, offShellSupp, betaSupp, ini=.true.
      
      if(ini) then
         ini = .false.
         onlyColSing = powheginput("#onlyColSing") > 0
         offShellSupp = powheginput("#offShellSupp") == 1
         betaSupp = powheginput("#betaSupp") == 1
         if(onlyColSing .and. iorder == 2) then
            write(*,*)
     1           ' add_threshold_terms: onlyColSing and iorder == 2 are incompatible. Exiting ...'
            call pwhg_exit(-1)
         endif
         if(onlyColSing .and. flg_smartsig) then
            write(*,*)
     1           ' add_threshold_terms: with onlyColSing also put smartsig 0 in powheg.input'
            write(*,*)
     1           ' since some subamplitude vanish. Cannot proceed ...'
            call pwhg_exit(-1)
         endif
      endif
c recover the value of the born, for checking
      born0 = thr_corr

c     Check that we are in the parton CM
      if(abs(p0(3,1)+p0(3,2))/(p0(0,1)+p0(0,2)) .gt. 1d-10) then
         write(*,*) ' add_threshold_terms: we are not in the parton CM! exiting ...'
         call pwhg_exit(-1)
      endif

      mt0 = tmass

      s0 =  2 * dotp(p0(:,1),p0(:,2))

      q0 = sqrt(s0)

      m1 = sqrt(dotp(p0(:,3),p0(:,3)))
      m2 = sqrt(dotp(p0(:,4),p0(:,4)))

c      write(*,*) m1,m2,bflav
      
      smooth = 1
      if(offShellSupp) then
         smooth = smooth * smoother(15d0, 30d0, 1d0, 0d0, abs(m1 - tmass))
         smooth = smooth * smoother(15d0, 30d0, 1d0, 0d0, abs(m2 - tmass))
      endif
c     this is the average beta of the two tops (using Kallen's function)
      pp1 = sqrt( ((s0 - m1**2 - m2**2)**2 - 4d0*m1**2*m2**2)/(4*s0) )
      if(betaSupp) then
         e1 = (s0-m2**2+m1**2)/(2*sqrt(s0))
         e2 = (s0-m1**2+m2**2)/(2*sqrt(s0))
         betaeff = pp1 * (1/e1+1/e2)/2
         smooth = smooth * smoother(1d0/3, 2d0/3, 1d0, 0d0, betaeff)
      endif

c     Compute the Born using the projected on shell momenta (the
c     same ones used by POWHEG for the computation of the matrix elements)
      s = 2 * dotp(p(:,1),p(:,2))
      if(abs((s-s0)/s) .gt. 1d-10) then
         write(*,*) ' add_threshold_terms: s and s0 differ: ',s,s0,s/s0
         write(*,*) ' exiting ...'
         call pwhg_exit(-1)
      endif
c     mt is the mass used in the matrix elements      
      mt = sqrt(dotp(p(:,3),p(:,3)))
c     v0 is the beta used in the matrix elements
      q = sqrt(s)
      rho = 4*mt**2/s
      beta = sqrt(1-rho)
c     Non-relativistic approximation to beta (to be used in subtraction term
c     in Fadin-Khoze formula
      betanr = sqrt((q-2*mt)/mt)
      tau1 = 2*dotp(p(:,1),p(:,3))/s
      tau2 = 1 - tau1
      Da = nc**2 - 1

      if(vflav(1) == 0) then
         if(fullSngOct == 1) then
            sngfrac = (1/Da*Cf/(tau1*tau2))
            octfrac = ((Da-1)/Da*Cf/(tau1*tau2)-Ca)
            tmp = sngfrac + octfrac
            sngfrac = sngfrac/tmp
            octfrac = octfrac/tmp
         else
            sngfrac = 2d0/7
            octfrac = 5d0/7
         endif
      else
         sngfrac = 0
         octfrac = 1
      endif

      if(onlyColSing) then
         octfrac = 0
      endif

      if(vflav(1) == 0) then
c   gluon fusion
         tmp = 2*Tf/Da*(Cf/(tau1*tau2)-Ca)
     1        *(tau1**2+tau2**2+rho-rho**2/(4*tau1*tau2))
      else
c     q qbar
         tmp = Cf**2/Da*(2*tau1**2+2*tau2**2+rho)
      endif
      tmp = tmp * (4*pi*st_alpha)**2

c This is the Matrix Elements born (we checked that it is equal)      
      born = tmp

      if(iorder == 1 .and. abs((born-born0)/(born+born0)) > 1d-10) then
         write(*,*) " add_threshold_terms: the born does not check: born, born0, born/born0=",
     1    born,born0,born/born0
         call pwhg_exit(-1)
      endif

      thr_corr = 0

c     The following is the enrgy that enters Khoze-Fadin formula.
c     E can become negative ...
      E = q0 - 2*tmass


c     Momentum for the calculation of the threshold alpha_s.
      if(alphathr < 0) then
c     The value below never goes below tmass * twidth ~ 15^2.
c     For negative E it corresponds to the square of the inverse radius.
         if(alphathrscale > 0) then
            thrscale2 = tmass * sqrt(alphathrscale**2+twidth**2)
         else
            thrscale2 = tmass * sqrt(E**2+twidth**2)
         endif
         as = coulombAlpha(thrscale2,st_lambda5MSB,-1)
      else
         as = alphathr
      endif


      if(vflav(1) == 0) then
         a1 = Cf * pi * as
         a8 = - pi/(2*nc) * as
      else
         a1 = 0
         a8 = - pi/(2*nc) * as
      endif
      k1_1 = a1 / (2*pi) * tmass
      k1_8 = a8 / (2*pi) * tmass

      thr_corr = born * (rhoall(iorder,as,betanr,tmass,k1_1,E,twidth) * sngfrac
     1    + rhoall(iorder,as,betanr,tmass,k1_8,E,twidth) * octfrac )
    
      thr_corr = thr_corr * smooth

      contains
      
      real(8) function smoother(xa,xb,va,vb,x)
c     
      real(8) xa,xb,va,vb,x
      real(8) a,b,c,d
      if(x/(xb-xa) < xa/(xb-xa) ) then
         smoother = va
      elseif(x/(xb-xa) > xb/(xb-xa)) then
         smoother = vb
      else
c     smoothly interpolates between va and vb, with zero derivtives
c     at the endpoints
         a = (va*xb**3-3*va*xa*xb**2+3*vb*xa**2*xb-vb*xa**3)/(xb-xa)**3
         b = -(6*(vb-va)*xa*xb)/(xb-xa)**3
         c = (3*(vb-va)*(xb+xa))/(xb-xa)**3
         d = -(2*(vb-va))/(xb-xa)**3
         smoother = d*x**3+c*x**2+b*x+a
      endif
      end function smoother

      real(8) function rhoall(iorder,as,beta,m,k1,E,G)
c     beta is the beta factor according to the kinematics
c     used in the matrix elements. It is neede here to subtract
c     the 1/beta singularity that arises in the virtual at NLO
      implicit none
      integer iorder
      real(8) as,beta,m,k1,E,G
      real(8) kp, km, rn
      real(8), parameter :: zeta2=1.644934066848227d0, zeta3=1.202056903159594d0,
     1    zeta4=1.082323233711138d0,pi=3.141592653589793d0
      integer n
      integer, save:: ordFadin
      logical, save :: ini = .true.

      if(ini) then
         ini = .false.
c ithreshold is in the common block of the containing program
         ithreshold=nint(powheginput("#ithreshold"))
         if(ithreshold < 0) ithreshold = 33
         if(  ithreshold /=0 .and. ithreshold /=1 .and. ithreshold /=2 .and.
     1        ithreshold /=3 .and. ithreshold /=4 .and. ithreshold /=6 .and. 
     2        ithreshold /=10 .and. ithreshold /=33 .and.  
     3        ithreshold /=34 .and. ithreshold /=35) then
            write(*,*) ' rhoall: ithreshold=',ithreshold,' not implemented; exiting ...'
            call pwhg_exit(-1)
         endif
      endif

      kp = sqrt(m/2*(sqrt(E**2+G**2)+E))

      if(ithreshold == 34) then
         rhoall = rhobnd(m,k1,E,G)
         goto 99
      endif
      if(ithreshold == 35) then
         rhoall = rhocont(iorder,as,beta,m,k1,E,G)
         goto 99
      endif

      if(ithreshold == 0) then
         rhoall = 0
         return
      endif
      
      km = sqrt(m/2*(sqrt(E**2+G**2)-E))

      rhoall = 0
      if(ithreshold >= 1) then
         if(iorder == 1) then
            rhoall = rhoall + 2*k1/m * atan(kp/km)
         elseif(iorder == 2) then
            rhoall = rhoall + 2*k1/m * atan(kp/km)
     1           - (kp/m)/beta * 2*k1/m * pi/2 * st_alpha/as
c     (kp/m will be divided away before returning. 1/beta is left, that matches what is
c     in the virtuals.            
         endif
      endif
      do n=1,10
         rn = n
         if(ithreshold >= 10) then
            rhoall = rhoall + 2*k1**2/(rn**4*m**2)*
     1           (k1 * G*rn+kp*(rn**2*sqrt(E**2+G**2)+k1**2/m)) * (
     2           -(k1**2*(2*E*m*rn**2+k1**2))/((G**2+E**2)*m**2 *
     3           ((k1**2/(m*rn**2)+E)**2+G**2)*rn**4) )
            cycle
         endif
         if(ithreshold >= 4) then
            rhoall = rhoall +
     1           (-(4*E*(G**2+E**2)**((-3.0E+0)/2.0E+0)*k1**4*kp)/(m**3*rn**4))
         endif
         if(ithreshold >= 5) then
            rhoall = rhoall
     1           -(4*E*G*k1**5)/((G**2+E**2)**2*m**3*rn**5)
         endif
         if(ithreshold >= 6) then
            rhoall = rhoall -(2*(G**2*sqrt(G**2+E**2)
     1   -3*E**2*sqrt(G**2+E**2)+2*E*G**2+2*E**3)*k1**6*kp)/((G**2+E**2)
     2   **3*m**4*rn**6)
         endif
      enddo
      if(ithreshold >= 10) then
         rhoall = rhoall + 2*k1**2/(m**2)*
     1        (k1 * G*zeta3+kp*(zeta2*sqrt(E**2+G**2)+zeta4*k1**2/m)) / (E**2+G**2)
         goto 99
      endif
         
      if(ithreshold >= 2) then
         rhoall = rhoall + (2*k1**2*kp*zeta2)/(sqrt(G**2+E**2)*m**2)
      endif
      if(ithreshold >= 3) then
         rhoall = rhoall + (2*G*k1**3*zeta3)/((G**2+E**2)*m**2)
      endif
      if(ithreshold >= 4) then
         rhoall = rhoall + (2*k1**4*kp*zeta4)/((G**2+E**2)*m**3)
      endif

 99   continue

      rhoall = rhoall / (kp/m)

      end function rhoall


      real(8) function rhocont(iorder, as, beta, m,k1,E,G)
      implicit none
      integer iorder
      real(8) as,beta,m,k1,E,G
      real(8) kp, km, rn
      real(8), parameter :: zeta2=1.644934066848227d0, zeta3=1.202056903159594d0,
     1     zeta4=1.082323233711138d0,pi=3.141592653589793d0
      integer n
      
      kp = sqrt(m/2*(sqrt(E**2+G**2)+E))
      km = sqrt(m/2*(sqrt(E**2+G**2)-E))

      rhocont = 0
      if(iorder == 1) then
         rhocont = rhocont + 2*k1/m * atan(kp/km)
      elseif(iorder == 2) then
         rhocont = rhocont + 2*k1/m * atan(kp/km)
     1        - (kp/m)/beta * 2*k1/m * pi/2 * st_alpha/as
c     (kp/m will be divided away before returning. 1/beta is left, that matches what is
c     in the virtuals.            
      endif

      do n=1,10
         rn = n
         rhocont = rhocont + 2*k1**2/(rn**4*m**2)*
     1        (-abs(k1)*G*rn+kp*(rn**2*sqrt(E**2+G**2)+k1**2/m)) * (
     2   -(k1**2*(2*E*m*rn**2+k1**2))/((G**2+E**2)*m**2 *
     3     ((k1**2/(m*rn**2)+E)**2+G**2)*rn**4) )
      enddo
      rhocont = rhocont + 2*k1**2/(m**2)*
     1  (-abs(k1)*G*zeta3+kp*(zeta2*sqrt(E**2+G**2)+zeta4*k1**2/m)) / (E**2+G**2)
      
      end function rhocont


      real(8) function rhobnd(m,k1,E,G)
      implicit none
      real(8) m,k1,E,G
      real(8) rn,kp
      real(8), parameter :: zeta2=1.644934066848227d0, zeta3=1.202056903159594d0,
     1     zeta4=1.082323233711138d0
      integer n
c     Begin debug code "altbnd". Replace the bound state contribution with its
c      gamma = 0, alpha^3 approximation 
      logical, save :: ini=.true., altbnd
      real(8), parameter :: pi = 3.141592653589793, pi2 = pi*pi
      real(8) Ecut
      include 'keysForReweight.h'

      real(8), save :: E0
      if(ini) then
         ini = .false.
         altbnd = powheginput('#altbnd') == 1d0
         E0 = powheginput('#E0')
      endif
c     end firs section of debug code

      if(k1 < 0) then
         rhobnd = 0
         return
      endif

      kp = sqrt(m/2*(sqrt(E**2+G**2)+E))

c Begin second section of debug code
      if(altbnd) then
         Ecut = 1
         if(E>E0 .and. E <  E0 + Ecut) then
c            thfac = sqrt(E)*(Ecut-E)**2 * (105/(16*Ecut**(3.5d0)))
            a1 = k1*(2*pi)/m
            rhobnd =  (m * zeta3/(2*pi2)) * a1**3
         else
            rhobnd = 0
         endif
         return
      endif
c End second section of debug code

      rhobnd = 0
      do n=1,10
         rn = n
         rhobnd = rhobnd + 2*k1**2/(rn**4*m**2)*
     1  (2* k1 * G*rn) * (
     2         -(k1**2*(2*E*m*rn**2+k1**2))/((G**2+E**2)*m**2 *
     3           ((k1**2/(m*rn**2)+E)**2+G**2)*rn**4) )
      enddo
      rhobnd = rhobnd + 2*k1**2/(m**2) * (2 * k1 * G*zeta3) / (E**2+G**2)
    
      end function rhobnd

      
      end

