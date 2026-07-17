      subroutine setborn(p,bflav,born,bornjk,bmunu)
      implicit none
      include 'nlegborn.h'
      include 'pwhg_math.h'
      include 'pwhg_st.h'
      include 'pwhg_kn.h'
      include 'pwhg_flg.h'
      integer nlegs
      parameter (nlegs=nlegborn)
      real * 8 p(0:3,nlegs),bornjk(nlegs,nlegs)
      integer bflav(nlegs)
      real * 8 bmunu(0:3,0:3,nlegs),born
      integer mu,mup
      real *8 v,n,b,bb
      parameter(v=nc**2-1,n=nc)
      parameter(b=(n**2-4)/(4*n))
C     Abbreviation of (4.*pi*st_alpha)**2
      real*8 gs4,xxx,yyy,xm2,p12,p13,p23,s,t1,t2,ro,thr_corr, sngfrac, octfrac
      real * 8 gtens(0:3,0:3)
      data gtens/1d0, 0d0, 0d0, 0d0,
     #           0d0,-1d0, 0d0, 0d0,
     #           0d0, 0d0,-1d0, 0d0,
     #           0d0, 0d0, 0d0,-1d0/
      real * 8 dotp
      external dotp
      save gtens
      p12=dotp(p(0,1),p(0,2))
      p13=dotp(p(0,1),p(0,3))
      p23=dotp(p(0,2),p(0,3))
      s=p12*2
      t1=p13/p12
      t2=1-t1
      xm2=kn_masses(3)**2
      ro=4*xm2/s

      gs4=(4*pi*st_alpha)**2

      if(bflav(1).eq.0.and.bflav(2).eq.0) then
c gluon fusion
c the following expression equals the amplitude squared, summed
c and averaged over spins and colours. It is equal to h^(0)_gg
c in NPB327(1988)49 (NDE2), eq.(2.1)
         born = 1/(2*v*n)*(v/(p13*p23)-2*n**2/p12**2)*
     1        (p13**2+p23**2+2*xm2*p12-(xm2*p12)**2/(p13*p23))
         xxx  = n**2/(4*v)*( (p12+2*xm2)/p23-(p12+2*xm2)/p13
     1        +xm2**2/p13**2-xm2**2/p23**2+2*(p23-p13)/p12 )
         yyy  = 1/(4*v*n**2)*
     1        (P13**2+P23**2+2*XM2*P12-(XM2*P12)**2/(P13*P23))
     2        *(1/(P13*P23)+2*N**2/P12**2)
         born = born*gs4
         xxx = xxx*gs4
         yyy = yyy*gs4
         bornjk(1,2) = (2*yyy+born*(2*n-2*cf))/2.0E+0
         bornjk(2,1) = bornjk(1,2)
         bornjk(1,3) = (-yyy-xxx+born*cf)/2.0E+0
         bornjk(3,1) = bornjk(1,3)
         bornjk(1,4) = (-yyy+xxx+born*cf)/2.0E+0
         bornjk(4,1) = bornjk(1,4)
         bornjk(2,3) = (-yyy+xxx+born*cf)/2.0E+0
         bornjk(3,2) = bornjk(2,3)
         bornjk(2,4) = (-yyy-xxx+born*cf)/2.0E+0
         bornjk(4,2) = bornjk(2,4)
         bornjk(3,4) = yyy
         bornjk(4,3) = bornjk(3,4)
         do mu=0,3
            do mup=0,3
      bmunu(mu,mup,1) = (n**2*(t2**2+t1**2)-1)*((p(mu,1)*p(mup,2)+p(mu,2
     1   )*p(mup,1))*(t2**2+t1**2+ro)-gtens(mu,mup)*s*(t2**2+t1**2)/2.0D
     2   +0+p(mu,1)*p(mup,1)*ro*t2/t1+p(mu,2)*p(mup,2)*ro*t1/t2+p(mu,3)*
     3   p(mup,3)*ro/(t1*t2)+(-p(mu,2)*p(mup,3)-p(mu,3)*p(mup,2))*ro/t2+
     4   (-p(mu,1)*p(mup,3)-p(mu,3)*p(mup,1))*ro/t1)/(n*s*t1*t2*v)/2.0D+
     5   0
c The two spin correlated amplitudes are equal!
      bmunu(mu,mup,1) =  bmunu(mu,mup,1) * gs4
      bmunu(mu,mup,2) = bmunu(mu,mup,1)
            enddo
         enddo
      else
         if(bflav(1).gt.0) then
            bb=b
         else
            bb=-b
         endif
c     q qbar annihilation
         born=cf**2/v*(2*(t1**2+t2**2)+ro) * gs4
         bornjk(1,2) = born*(cf-ca/2)
         bornjk(2,1) = bornjk(1,2)
         bornjk(1,3) = born*(ca/4+bb)
         bornjk(3,1) = bornjk(1,3)
         bornjk(1,4) = born*(ca/4-bb)
         bornjk(4,1) = bornjk(1,4)
         bornjk(2,3) = born*(ca/4-bb)
         bornjk(3,2) = bornjk(2,3)
         bornjk(2,4) = born*(ca/4+bb)
         bornjk(4,2) = bornjk(2,4)
         bornjk(3,4) = born*(cf-ca/2)
         bornjk(4,3) = bornjk(3,4)
      endif

      if(flg_bornonly .and. flg_LOevents) then
         thr_corr = born        ! this is a hack to pass the born value to the
                                ! routine for testing its own calculation of the born
         call add_threshold_terms(1,p,bflav,thr_corr, sngfrac, octfrac)
         born = born*(sngfrac + octfrac) + thr_corr
      endif

      end



c The following is called by setborn when bornonly and LOevents are set
      subroutine add_threshold_terms(iorder,p,vflav,thr_corr, sngfrac, octfrac)
      implicit none
c     iorder = 1 for Born; 2 for NLO, etc.
c     ithreshold = 1: add NLO as/beta term
c     ithreshold = 2: add also NNLO as^2/beta^2 term
c     ithreshold = 3: add also NNNLO as^3 delta(E) term
c     ithreshold = 4: add also NNNNLO as^4 delta(E) term
c     ithreshold = 33 : include exact Sommerfeld factor plus delta tern
c     ithreshold = 34 : include delta term ( + Born)
c     ithreshold = 35 : include only Sommerfeld factor
      include 'nlegborn.h'
      include 'pwhg_st.h'
      include 'pwhg_math.h'
      include 'pwhg_flg.h'
      include 'MEcoupl.inc'
c     if 2 we are called from setthr_corr, if 1 from the Born
      integer iorder
      real * 8 thr_corr, sngfrac, octfrac
      integer, parameter:: nlegs = nlegborn
      real * 8 p(0:3,nlegs)
      integer vflav(nlegs)
      real * 8 bornjk(nlegs,nlegs)
      real * 8 bmunu(0:3,0:3,nlegs),born
      real * 8 mt,mt2,mt3,s,rho,v,a1,a8,E,thfac,
     1 tau1, tau2, Da, tmp, as, v0, regfac
      real * 8, parameter:: zeta3=1.202056903159594d0
      real * 8 powheginput, dotp, coulombAlpha
      include 'keysForReweight.h'
      real * 8 Ecut, thr_corr0, thrscale2
      logical, save :: onlyColSing, ini=.true.
      if(ini) then
         onlyColSing = powheginput("#onlyColSing") > 0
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
         ini = .false.
      endif

c      if(ithreshold == 34 .and. iorder == 2) then
c         write(*,*) 'add_threshold_terms: ithreshold == 35 and iorder == 2'
c         write(*,*) ' not allowed. Exiting ...'
c         call pwhg_exit(-1)
c      endif

c     Check that we are in the parton CM
      if(abs(p(3,1)+p(3,2))/(p(0,1)+p(0,2)) .gt. 1d-10) then
         write(*,*) ' add_threshold_terms: we are not in the parton CM! exiting ...'
         call pwhg_exit(-1)
      endif

c     This is only for the born, where    thr_corr is set to the value of the born
c     cross section for testing purposes
      thr_corr0 = thr_corr

      thr_corr = 0

      mt2 = p(0,3)**2 - p(1,3)**2 - p(2,3)**2 - p(3,3)**2
      s =  2 * dotp(p(:,1),p(:,2))
      if(mt2<0) then
         write(*,*) ' Add_threshold_term: got mt2 = ',mt2
         write(*,*) ' exiting ...'
         call pwhg_exit(-1)
      endif
      mt = sqrt(mt2)
      mt3 = mt**3
      rho = 4*mt2/s

      if(s < 4*mt2) then
         write(*,*) 'add_threshold_terms: s < 4mt2, s, 4mt2=', s, 4*mt2, ' exiting ...'
         call exit(-1)
      endif

      v = sqrt(1-4*mt2/s)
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

      if(ithreshold < 0) then
         write(*,*) ' add_threshold_terms: ithreshold is absent, we set it to 33,'
         write(*,*) ' i.e. full Sommerfeld factor plus boud states by default'
         ithreshold = 33
      endif
c     If ithresold is absent or zero, it returns      
      if(ithreshold == 0) return

      

c

      if(vflav(1) == 0) then
c   gluon fusion
         tmp = 2*Tf/Da*(Cf/(tau1*tau2)-Ca)
     1        *(tau1**2+tau2**2+rho-rho**2/(4*tau1*tau2))
      else
c     q qbar
         tmp = Cf**2/Da*(2*tau1**2+2*tau2**2+rho)
      endif
      tmp = tmp * (4*pi*st_alpha)**2

      born = tmp

      if(flg_bornonly .and. flg_LOevents) then
         if(abs((thr_corr0-born)/thr_corr0)> 1d-4) then
            write(*,*) 'add+threshold_terms: error, Born does not check'
            write(*,*) thr_corr0/born
            call exit(-1)
         endif
      endif

      E = sqrt(s)-2*mt
c     Momentum for the calculation of the threshold alpha_s.
      if(alphathr < 0) then
c     The value below never goes below tmass * twidth ~ 15^2.
c     For negative E it corresponds to the square of the inverse radius.
         if(alphathrscale > 0) then
            thrscale2 = tmass * sqrt(alphathrscale**2+twidth**2)
         else
            thrscale2 = mt * sqrt(E**2+twidth**2)
         endif
         as = coulombAlpha(thrscale2,st_lambda5MSB,-1)
      else
         as = alphathr
      endif


      if(ithreshold > 6) then
         if(ithreshold < 33 .or. ithreshold > 35) then
            write(*,*) 'add_threshold_terms: ithreshold= ',
     1           ithreshold, ' not admissible, exiting ...'
            call exit(-1)
         endif
         if(vflav(1) == 0) then
! the following is the argument of the Sommerfeld factor
            a1 = Cf*pi*as/v
            a8 = - pi/(2*nc)*as/v
         else
            a1 = 0
            a8 = - pi/(2*nc)*as/v
         endif
         if(ithreshold == 33 .or. ithreshold == 35) then
            thr_corr = born *
     1           (sngfrac * (FSommerfeld(a1)-1) + octfrac * (FSommerfeld(a8)-1))
            if(iorder == 2) then
c     Subtract O(alpha) evaluated at the high scale
               thr_corr = thr_corr - born * (sngfrac*a1/2 + octfrac*a8/2)*st_alpha/as
            endif
         else
            thr_corr = 0
         endif
! Bound state contribution, only for colour singlet
         Ecut = thresholdEcut
!     delta term (O(as^3)
         ! E=sqrt(s-4*mt2)  ERRORE
         E = sqrt(s)-2*mt
         if(powheginput("#shiftInDelta") == 1d0) then
!     Here we shift the peak at larger valus of E. We cannot shift below,
!     because we are computing here at zero width, i.e. below threshold
!     the cross section is strictly zero.
            E = E - mt*(cf * as)**2/4
         endif
         if(E > 0 .and. E < Ecut) then
! This is an approximate delta function in E
            ! thfac = E*(Ecut-E)**2 * (12/(3-8*Ecut+6*Ecut**2)) Error
            thfac = sqrt(E)*(Ecut-E)**2 * (105/(16*Ecut**(3.5d0)))
            if(vflav(1) == 0 .and. (ithreshold == 33 .or. ithreshold == 34)) then
               a1 = Cf*pi*as
!     Here we divide by 2 pi^2, at variance with ithreshold = 3 where
!     we divided by 4 pi^2
               thr_corr = thr_corr + born/v * thfac *
     1              (mt * zeta3/(2*pi2)) * sngfrac * a1**3
            endif
         endif
! Nothing else is to be added         
         goto 99
      endif
         
      
c     iorder is 1 for the Born, 2 for the NLO
      
      if(ithreshold >=1) then
!     include 1/v term (O(as))
         a1 = Cf*pi*as/v
         a8 = - pi/(2*nc)*as/v
         thr_corr = thr_corr + born * (sngfrac*a1/2 + octfrac*a8/2)
         if(iorder == 2) then
c     Subtract O(alpha) evaluated at the high scale
            thr_corr = thr_corr - born * (sngfrac*a1/2 + octfrac*a8/2)*st_alpha/as
         endif
      endif

      if(iorder <= 2 .and. ithreshold >= 2) then
!     include 1/v^2 term (O(as^2))
         a1 = Cf*pi*as/v
         a8 = - pi/(2*nc)*as/v
         thr_corr = thr_corr + born * (sngfrac*a1**2/12 + octfrac*a8**2/12)
      endif

      if(iorder <= 3 .and. ithreshold >= 3) then
         Ecut = thresholdEcut
!     delta term (O(as^3)
         ! E=sqrt(s-4*mt2)  ERRORE
         E = sqrt(s)-2*mt
         if(E < Ecut) then
! This is an approximate delta function in E
            ! thfac = E*(Ecut-E)**2 * (12/(3-8*Ecut+6*Ecut**2)) Error
            thfac = sqrt(E)*(Ecut-E)**2 * (105/(16*Ecut**(3.5d0)))
            a1 = Cf*pi*as
            a8 = - pi/(2*nc)*as
!     In the octect case there is no contribution from the bound state,
!     So, only the continuum contributes; the sign is opposite
            thr_corr = thr_corr + born/v * thfac *
     1              (mt * zeta3/(4*pi2))*(sngfrac*a1**3 + octfrac*a8**3)
         endif
      endif


      if(iorder <= 4 .and. ithreshold >= 4) then
!     include 1/v^2 term (O(as^2))
         v0 = sqrt(2 * thresholdEcut/mt)
         regfac = v**2 * finterp4(v,v0)
         a1 = Cf*pi*as/v
         a8 = - pi/(2*nc)*as/v
         thr_corr = thr_corr + born * (- sngfrac*a1**4 - octfrac*a8**4)/720 * regfac
      endif

 
      if(iorder <= 6 .and. ithreshold >= 6) then
!     include 1/v^2 term (O(as^2))
         v0 = sqrt(2 * thresholdEcut/mt)
         regfac = v**4 * finterp6(v,v0)
         a1 = Cf*pi*as/v
         a8 = - pi/(2*nc)*as/v
         thr_corr = thr_corr + born * (sngfrac*a1**6 + octfrac*a8**6)/30240 * regfac
      endif

 99   continue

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

      double precision function FSommerfeld(z)
      implicit none
      double precision z
      if(z == 0) then
         FSommerfeld = 1
      else
         FSommerfeld = z/(1-exp(-z))
      endif
      end
      
      double precision function finterp4(x,x0) result(val)
      implicit none
      real(8), intent(in) :: x, x0
      real(8) :: a, b, c

! Coefficients of the cubic polynomial
      a = -24.0d0 / x0**5
      b =  45.0d0 / x0**4
      c = -20.0d0 / x0**3

      if (x >= x0) then
         val = 1.0d0 / x**2
      else if (x >= 0.0d0) then
         val = a*x**3 + b*x**2 + c*x
      else
! Optional: define behavior for x < 0
         val = 0.0d0
      end if

      end function finterp4
 
      function finterp6(x, x0) result(val)
      implicit none
      real(8), intent(in) :: x, x0
      real(8) :: val
      
      if (x >= x0) then
         val = 1.0d0 / x**4
      else if (x > 0.0d0) then
         val = 35.0d0/x0**4 - 224.0d0*x/x0**5 + 350.0d0*x**2/x0**6 - 160.0d0*x**3/x0**7
      else
         val = 0.0d0
      end if
      end function finterp6

     
      end


      
      subroutine born_suppression(fact)
      implicit none
      include 'nlegborn.h'
      include 'pwhg_flst.h'
      include 'pwhg_kn.h'
      logical ini
      data ini/.true./
      real * 8 fact,pt2,pt2supp,powheginput,pt
      save ini,pt2supp,pt
      if (ini) then
         pt = powheginput("#bornsuppfact")         
         ini = .false.
         pt2supp = pt**2
      endif
      if (pt.lt.0) then
         fact=1d0
      else         
         pt2=kn_pborn(1,3)**2+kn_pborn(2,3)**2+kn_masses(3)**2
         fact=(pt2/(pt2+pt2supp))**3
      endif
      end



      subroutine finalize_lh
      implicit none
      logical, save:: ini=.true., nospincorr
      real * 8 powheginput
c This should not be here, or perhaps finalize_lh should be
c called tail_lh.
      if(ini) then
         nospincorr = powheginput("#nospincorr").eq.1
      endif

c In case of a real event, replace
c all colours with those computed using the planar approximation
c to the real cross section
      call realcolour_lh
      call ttdecay

      if(nospincorr) then
c perform a random rotation of the t (tbar) decay products in the
c t (tbar) rest frame
         if(ini) then
            write(*,*) ' rotating randomly the t and tbar systems'
            ini = .false.
         endif
         call randomrotate(3)
         call randomrotate(4)
      endif

      call lhefinitemasses
      END


      subroutine borncolour_lh
c Sets up the colour for the given flavour configuration
c already filled in the Les Houches interface.
c In case there are several colour structure, one
c should pick one with a probability proportional to
c the value of the corresponding cross section, for the
c kinematics defined in the Les Houches interface
      implicit none
      include 'LesHouches.h'
      include 'nlegborn.h'
      include 'pwhg_flst.h'
      include 'pwhg_kn.h'
      integer iclabel
      common/ciclabel/iclabel
      real * 8 random
      external random
      iclabel=500
      if(idup(1).eq.21) then
c gg
         if(random().gt.0.5d0) then
            call clinkqgga
     1           (icolup(1,3),icolup(1,1),icolup(1,2),icolup(1,4))
         else
            call clinkqgga
     1           (icolup(1,3),icolup(1,2),icolup(1,1),icolup(1,4))
         endif
      elseif(idup(1).gt.0) then
         call clinkqa(icolup(1,3),icolup(1,1))
         call clinkqa(icolup(1,2),icolup(1,4))
      else
         call clinkqa(icolup(1,3),icolup(1,2))
         call clinkqa(icolup(1,1),icolup(1,4))
      endif
c     1 and 2 are incoming! conjugate color
      call conjcolor(icolup(1,1))
      call conjcolor(icolup(1,2))
      end


      subroutine conjcolor(cl)
      integer cl(2),i
      i=cl(1)
      cl(1)=cl(2)
      cl(2)=i
      end


      subroutine realcolour_lh
      implicit none
      include 'LesHouches.h'
      character * 2 genprc
      integer jflreal
      integer igluon
      parameter (igluon=21)
      real * 8 xm2,t512,t152,t125,t521,t251,t215,t1r,t2r,t5r
      integer iclabel
      common/ciclabel/iclabel
      integer ipick,ichoice
      external ipick
      iclabel=500
      if(nup.eq.4) return
      if(idup(1).eq.igluon.and.idup(2).eq.igluon) then
         genprc='gg'
      elseif(idup(1).eq.igluon) then
         genprc='gq'
         jflreal=-idup(2)
      elseif(idup(2).eq.igluon) then
         genprc='qg'
         jflreal=idup(1)
      else
         jflreal=idup(1)
         genprc='qq'
      endif
      xm2=pup(5,3)**2
      if(genprc.eq.'gg') then
         call ggplanar(pup(1,1),1,pup(1,2),1,pup(1,5),1,
     1        pup(1,3),pup(1,4),xm2,
     2        t512,t152,t125,t521,t251,t215)
         ichoice=ipick(t512,t152,t125,t521,t251,t215)
         if(ichoice.eq.1) then
            call clinkqggga(icolup(1,3),icolup(1,5),
     1           icolup(1,1),icolup(1,2),icolup(1,4))
         elseif(ichoice.eq.2) then
            call clinkqggga(icolup(1,3),icolup(1,1),
     1           icolup(1,5),icolup(1,2),icolup(1,4))
         elseif(ichoice.eq.3) then
            call clinkqggga(icolup(1,3),icolup(1,1),
     1           icolup(1,2),icolup(1,5),icolup(1,4))
         elseif(ichoice.eq.4) then
            call clinkqggga(icolup(1,3),icolup(1,5),
     1           icolup(1,2),icolup(1,1),icolup(1,4))
         elseif(ichoice.eq.5) then
            call clinkqggga(icolup(1,3),icolup(1,2),
     1           icolup(1,5),icolup(1,1),icolup(1,4))
         elseif(ichoice.eq.6) then
            call clinkqggga(icolup(1,3),icolup(1,2),
     1           icolup(1,1),icolup(1,5),icolup(1,4))
         endif
c     1 and 2 are incoming
         call conjcolor(icolup(1,1))
         call conjcolor(icolup(1,2))
      elseif(genprc.eq.'qq'.and.jflreal.gt.0) then
c     quark antiquark incoming: antiquark-quark outgoing
         call qqbplanar(pup(1,1),1,pup(1,2),1,pup(1,5),1,
     1        pup(1,3),pup(1,4),xm2,t1r,t2r)
         ichoice=ipick(t1r,t2r,0d0,0d0,0d0,0d0)
         if(ichoice.eq.1) then
            call clinkqga(icolup(1,3),icolup(1,5),icolup(1,1))
            call clinkqa(icolup(1,2),icolup(1,4))
         else
            call clinkqa(icolup(1,3),icolup(1,1))
            call clinkqga(icolup(1,2),icolup(1,5),icolup(1,4))
         endif
         call conjcolor(icolup(1,1))
         call conjcolor(icolup(1,2))
      elseif(genprc.eq.'qq'.and.jflreal.lt.0) then
c     antiquark-quark
         call qqbplanar(pup(1,2),1,pup(1,1),1,pup(1,5),1,
     1        pup(1,3),pup(1,4),xm2,t2r,t1r)
         ichoice=ipick(t2r,t1r,0d0,0d0,0d0,0d0)
         if(ichoice.eq.1) then
            call clinkqga(icolup(1,3),icolup(1,5),icolup(1,2))
            call clinkqa(icolup(1,1),icolup(1,4))
         else
            call clinkqa(icolup(1,3),icolup(1,2))
            call clinkqga(icolup(1,1),icolup(1,5),icolup(1,4))
         endif
         call conjcolor(icolup(1,1))
         call conjcolor(icolup(1,2))
      elseif(genprc.eq.'qg'.and.jflreal.gt.0) then
c     quark-gluone
         call qqbplanar(pup(1,1),1,pup(1,5),-1,pup(1,2),-1,
     1        pup(1,3),pup(1,4),xm2,t1r,t5r)
         ichoice=ipick(t1r,t5r,0d0,0d0,0d0,0d0)
         if(ichoice.eq.1) then
            call clinkqga(icolup(1,3),icolup(1,2),icolup(1,1))
            call clinkqa(icolup(1,5),icolup(1,4))
         else
            call clinkqa(icolup(1,3),icolup(1,1))
            call clinkqga(icolup(1,5),icolup(1,2),icolup(1,4))
         endif
         call conjcolor(icolup(1,1))
         call conjcolor(icolup(1,2))
      elseif(genprc.eq.'qg'.and.jflreal.lt.0) then
c     antiquark-gluon
         call qqbplanar(pup(1,5),-1,pup(1,1),1,pup(1,2),-1,
     1        pup(1,3),pup(1,4),xm2,t5r,t1r)
         ichoice=ipick(t5r,t1r,0d0,0d0,0d0,0d0)
         if(ichoice.eq.1) then
            call clinkqga(icolup(1,3),icolup(1,2),icolup(1,5))
            call clinkqa(icolup(1,1),icolup(1,4))
         else
            call clinkqa(icolup(1,3),icolup(1,5))
            call clinkqga(icolup(1,1),icolup(1,2),icolup(1,4))
         endif
         call conjcolor(icolup(1,1))
         call conjcolor(icolup(1,2))
      elseif(genprc.eq.'gq'.and.jflreal.lt.0) then
c     gluon-quark
         call qqbplanar(pup(1,2),1,pup(1,5),-1,pup(1,1),-1,
     1        pup(1,3),pup(1,4),xm2,t2r,t5r)
         ichoice=ipick(t2r,t5r,0d0,0d0,0d0,0d0)
         if(ichoice.eq.1) then
            call clinkqga(icolup(1,3),icolup(1,1),icolup(1,2))
            call clinkqa(icolup(1,5),icolup(1,4))
         else
            call clinkqa(icolup(1,3),icolup(1,2))
            call clinkqga(icolup(1,5),icolup(1,1),icolup(1,4))
         endif
         call conjcolor(icolup(1,1))
         call conjcolor(icolup(1,2))
      elseif(genprc.eq.'gq'.and.jflreal.gt.0) then
c     gluon-antiquark
         call qqbplanar(pup(1,5),-1, pup(1,2),1,pup(1,1),-1,
     1        pup(1,3),pup(1,4),xm2,t5r,t2r)
         ichoice=ipick(t5r,t2r,0d0,0d0,0d0,0d0)
         if(ichoice.eq.1) then
            call clinkqga(icolup(1,3),icolup(1,1),icolup(1,5))
            call clinkqa(icolup(1,2),icolup(1,4))
         else
            call clinkqa(icolup(1,3),icolup(1,5))
            call clinkqga(icolup(1,2),icolup(1,1),icolup(1,4))
         endif
         call conjcolor(icolup(1,1))
         call conjcolor(icolup(1,2))
      endif
      end


c Subroutine to link colours for
c quark - gluon -gluon  -gluon - aquark
c in planar order
      subroutine clinkqggga(ic1,ic2,ic3,ic4,ic5)
      integer iclabel
      common/ciclabel/iclabel
      integer ic1(2),ic2(2),ic3(2),ic4(2),ic5(2)
c ic1 is a quark: has colour, zero anticolor
      ic1(1)=iclabel+2
      ic1(2)=0
c ic2 is a gluon: link to quark
      ic2(1)=iclabel+3
      ic2(2)=iclabel+2
c ic3 is a gluon
      ic3(1)=iclabel+4
      ic3(2)=iclabel+3
c ic4 is an gluon
      ic4(1)=iclabel+5
      ic4(2)=iclabel+4
c ic5 is an antiquark
      ic5(1)=0
      ic5(2)=iclabel+5
      iclabel=iclabel+10
      end

c Subroutine to link colours for
c quark - gluon -gluon - aquark
c in planar order
      subroutine clinkqgga(ic1,ic2,ic3,ic4)
      integer iclabel
      common/ciclabel/iclabel
      integer ic1(2),ic2(2),ic3(2),ic4(2)
c ic1 is a quark: has colour, zero anticolor
      ic1(1)=iclabel+2
      ic1(2)=0
c ic2 is a gluon: link to quark
      ic2(1)=iclabel+3
      ic2(2)=iclabel+2
c ic3 is a gluon
      ic3(1)=iclabel+4
      ic3(2)=iclabel+3
c ic4 is an anti-quark
      ic4(1)=0
      ic4(2)=iclabel+4
      iclabel=iclabel+10
      end

c Subroutine to link colours for
c quark - gluon - aquark
c in planar order
      subroutine clinkqga(ic1,ic2,ic3)
      integer iclabel
      common/ciclabel/iclabel
      integer ic1(2),ic2(2),ic3(2)
c ic1 is a quark: has colour, zero anticolor
      ic1(1)=iclabel+2
      ic1(2)=0
c ic2 is a gluon: link to quark
      ic2(1)=iclabel+3
      ic2(2)=iclabel+2
c ic3 is an antiquark
      ic3(1)=0
      ic3(2)=iclabel+3
      iclabel=iclabel+10
      end

c Subroutine to link colours for
c quark - aquark
c in planar order
      subroutine clinkqa(ic1,ic2)
      integer iclabel
      common/ciclabel/iclabel
      integer ic1(2),ic2(2)
c ic1 is a quark: has colour, zero anticolor
      ic1(1)=iclabel+2
      ic1(2)=0
c ic2 is an antiquark
      ic2(1)=0
      ic2(2)=iclabel+2
      iclabel=iclabel+10
      end

      subroutine ggplanar(p1,ip1,p2,ip2,k,ik,k1,k2,m2,
     # tr12,t1r2,t12r,tr21,t2r1,t21r)
      implicit none
      real * 8 p1(4),p2(4),k(4),k1(4),k2(4)
      REAL * 8 s,tk,uk,q1,q2,q1c,q2c,w1,w2,m,s2,
     # m2,tr12,t1r2,t12r,tr21,t2r1,t21r
      integer ip1,ip2,ik
      real * 8 dotprod
      external dotprod
      m=sqrt(m2)
      s=2*dotprod(p1,p2)*ip1*ip2
      tk=-2*dotprod(p1,k)*ip1*ik
      uk=-2*dotprod(p2,k)*ip2*ik
      q1=-2*dotprod(p1,k1)*ip1
      q2=-2*dotprod(p2,k2)*ip2
c Planar invariant squared amplitudes, summed over spins and color   
c for the planar g g -> q qbar g process; misses a factor Ncolor^4   
c k1: quark momentum
c k2: anti-quark momentum   
c p1: incoming gluon momentum   
c p2: incoming gluon momentum   
c k: radiated gluon momentum   
c   
c Planar configurations are obtained with the gluon all on the same
c side of the fermion line; a given colour flow is specified by
c the ordering of the attachment of the gluons on the fermion
c line. For example: k1,k,p1,p2,k2 is the color structure
c                             
c    k1 -<----||--<--  ---<---  ---<--- k2
c             ||     ||       ||       
c             ^V     ^V       ^V       
c             ||     ||       ||       
c             ||     ||       ||       
c             k      p1       p2
c
c
c return values:   
c tr12: planar configuration k1,k,p1,p2,k2   
c t1r2:                      k1,p1,k,p2,k2   
c t12r:                      k1,p1,p2,k,k2   
c tr21:                      k1,k,p2,p1,k2   
c t2r1:                      k1,p2,k,p1,k2   
c t21r:                      k1,p2,p1,k,k2   
c txyz: xyz stand for incoming gluon 1, 2, and radiated gluon (r)   
c   
c    d(p1,p1)=0   
c    d(p2,p2)=0   
c    d(k,k)=0   
c    d(k1,k1)=m2   
c    d(k2,k2)=m2   
c    d(p1,p2)=s/2   
c    d(p1,k)=-tk/2   
c    d(p2,k)=-uk/2   
c    d(p1,k1)=-q1/2   
c    d(p2,k2)=-q2/2   
c    d(k1,k2)=(s2-2*m2)/2   
c    d(p1,k2)=-q1c/2   
c    d(p2,k1)=-q2c/2   
c    d(k,k1)=w1/2   
c    d(k,k2)=w2/2   
c   
c  Relations among invariants   
c   
      s2=s+tk+uk   
      q1c=-s-tk-q1   
      q2c=-s-uk-q2   
      w1=-q1+q2-tk   
      w2=q1-q2-uk   
      TR12 = -(8*Q2*S*S2*TK*W1**5+(8*Q2*S*S2*TK**2+(8*Q2*S*S2**2+(-16*Q2
     1   *S**2-16*Q2**2*S)*S2)*TK-8*M**2*S**2*S2**2)*W1**4+(6*Q2*S*S2*TK
     2   **3+((8*M**2*Q2-24*Q2**2)*S-12*Q2*S**2)*S2*TK**2+(6*Q2*S*S2**3+
     3   ((-12*Q2-16*M**2)*S**2+8*M**2*Q2*S)*S2**2+(12*Q2*S**3+(24*Q2**2
     4   -16*M**2*Q2)*S**2+24*Q2**3*S)*S2)*TK+16*M**2*Q2*S**2*S2**2-16*M
     5   **2*Q2*S**3*S2)*W1**3+((2*Q2*S*S2-8*M**2*Q2**2)*TK**4+((-6*Q2*S
     6   **2+(8*M**2*Q2-12*Q2**2)*S+16*M**2*Q2**2)*S2-16*M**2*Q2**2*S)*T
     7   K**3+((-12*M**2*S**2-8*M**2*Q2**2)*S2**2+(6*Q2*S**3+(24*Q2**2-1
     8   6*M**2*Q2)*S**2+(24*Q2**3-8*M**2*Q2**2)*S)*S2-24*M**2*Q2**2*S**
     9   2)*TK**2+(2*Q2*S*S2**4+(8*M**2*Q2*S-6*Q2*S**2)*S2**3+(6*Q2*S**3
     :   +(-8*M**2*Q2-16*M**4)*S**2)*S2**2+(-4*Q2*S**4+(-12*Q2**2-16*M**
     ;   2*Q2)*S**3+(-24*Q2**3-8*M**2*Q2**2)*S**2-16*Q2**4*S)*S2-16*M**2
     <   *Q2**2*S**3)*TK-8*M**2*Q2**2*S**2*S2**2+16*M**2*Q2**2*S**3*S2-8
     =   *M**2*Q2**2*S**4)*W1**2+((-2*Q2*S**2-4*Q2**2*S)*S2*TK**4+((6*Q2
     >   **2*S-4*M**2*S**2)*S2**2+((6*Q2**2-4*M**2*Q2)*S**2+(12*Q2**3-16
     ?   *M**2*Q2**2+16*M**4*Q2)*S-16*M**2*Q2**3)*S2)*TK**3+(-6*Q2**2*S*
     @   S2**3+((-12*M**2*Q2-16*M**4)*S**2+(-12*Q2**3-8*M**2*Q2**2-16*M*
     1   *4*Q2)*S+16*M**2*Q2**3)*S2**2+(-2*Q2*S**4+(-6*Q2**2-4*M**2*Q2)*
     2   S**3+(-12*Q2**3-16*M**2*Q2**2+16*M**4*Q2)*S**2+(-16*Q2**4-16*M*
     3   *2*Q2**3)*S)*S2)*TK**2+(2*Q2**2*S*S2**4+(6*Q2**3+8*M**2*Q2**2+1
     4   6*M**4*Q2)*S*S2**3+((8*Q2**4+8*M**2*Q2**3)*S-16*M**4*Q2*S**2)*S
     5   2**2+(2*Q2**2*S**4+(6*Q2**3+8*M**2*Q2**2+16*M**4*Q2)*S**3+(8*Q2
     6   **4+8*M**2*Q2**3)*S**2+8*Q2**5*S)*S2)*TK)*W1+(-4*M**2*Q2*S**3+(
     7   -12*M**2*Q2**2-16*M**4*Q2-16*M**6)*S**2+(-16*M**2*Q2**3-16*M**4
     8   *Q2**2)*S-8*M**2*Q2**4)*S2**2*TK**2)/(Q2**2*S**2*S2**2*TK**2*W1
     9   **2)
      T1R2 = ((2*Q1*Q2*S2*TK**2+(4*Q1**2*Q2-2*Q1*Q2**2)*S2*TK+8*M**2*Q1*
     1   *2*Q2**2)*UK**4+((4*M**2*Q2*S2**2+(6*Q1*Q2**2+(4*M**2*Q1-6*Q1**
     2   2)*Q2)*S2)*TK**2+(-6*Q1**2*Q2*S2**2+(-6*Q1*Q2**3+(12*Q1**2-8*M*
     3   *2*Q1)*Q2**2+(-12*Q1**3+16*M**2*Q1**2-16*M**4*Q1)*Q2)*S2+16*M**
     4   2*Q1**2*Q2**2)*TK+(16*M**2*Q1**3*Q2-16*M**2*Q1**2*Q2**2)*S2)*UK
     5   **3+(2*Q1*Q2*S2*TK**4+(4*M**2*Q1*S2**2+((6*Q1**2+4*M**2*Q1)*Q2-
     6   6*Q1*Q2**2)*S2)*TK**3+((12*M**2*Q2**2+(12*M**2*Q1+16*M**4)*Q2+1
     7   2*M**2*Q1**2+16*M**4*Q1+16*M**6)*S2**2+(12*Q1*Q2**3+(16*M**2*Q1
     8   -24*Q1**2)*Q2**2+(12*Q1**3+16*M**2*Q1**2-16*M**4*Q1)*Q2)*S2+24*
     9   M**2*Q1**2*Q2**2)*TK**2+(6*Q1**2*Q2*S2**3+((12*Q1**3+8*M**2*Q1*
     :   *2+16*M**4*Q1)*Q2+16*M**2*Q1**3+16*M**4*Q1**2)*S2**2+(-8*Q1*Q2*
     ;   *4+(24*Q1**2-8*M**2*Q1)*Q2**3+(8*M**2*Q1**2-24*Q1**3)*Q2**2+(16
     <   *Q1**4+16*M**2*Q1**3)*Q2)*S2)*TK+(8*M**2*Q1**2*Q2**2-16*M**2*Q1
     =   **3*Q2+8*M**2*Q1**4)*S2**2)*UK**2+((4*Q1*Q2**2-2*Q1**2*Q2)*S2*T
     >   K**4+(-6*Q1*Q2**2*S2**2+(-12*Q1*Q2**3+(12*Q1**2+16*M**2*Q1)*Q2*
     ?   *2+(-6*Q1**3-8*M**2*Q1**2-16*M**4*Q1)*Q2)*S2+16*M**2*Q1**2*Q2**
     @   2)*TK**3+(6*Q1*Q2**2*S2**3+((12*Q1+16*M**2)*Q2**3+(8*M**2*Q1+16
     1   *M**4)*Q2**2+16*M**4*Q1*Q2)*S2**2+(16*Q1*Q2**4+(16*M**2*Q1-24*Q
     2   1**2)*Q2**3+(24*Q1**3+8*M**2*Q1**2)*Q2**2+(-8*Q1**4-8*M**2*Q1**
     3   3)*Q2)*S2)*TK**2+((-2*Q1*Q2**2-2*Q1**2*Q2)*S2**4+(-6*Q1*Q2**3-8
     4   *M**2*Q1*Q2**2+(-6*Q1**3-8*M**2*Q1**2-16*M**4*Q1)*Q2)*S2**3+(-8
     5   *Q1*Q2**4-8*M**2*Q1*Q2**3+(-8*Q1**4-8*M**2*Q1**3)*Q2)*S2**2+(-8
     6   *Q1*Q2**5+16*Q1**2*Q2**4-24*Q1**3*Q2**3+16*Q1**4*Q2**2-8*Q1**5*
     7   Q2)*S2)*TK)*UK+8*M**2*Q1**2*Q2**2*TK**4+(16*M**2*Q1*Q2**3-16*M*
     8   *2*Q1**2*Q2**2)*S2*TK**3+(8*M**2*Q2**4-16*M**2*Q1*Q2**3+8*M**2*
     9   Q1**2*Q2**2)*S2**2*TK**2)/(Q1**2*Q2**2*S2**2*TK**2*UK**2)
      T12R = -(8*Q1*S*S2*UK*W2**5+(8*Q1*S*S2*UK**2+(8*Q1*S*S2**2+(-16*Q1
     1   *S**2-16*Q1**2*S)*S2)*UK-8*M**2*S**2*S2**2)*W2**4+(6*Q1*S*S2*UK
     2   **3+((8*M**2*Q1-24*Q1**2)*S-12*Q1*S**2)*S2*UK**2+(6*Q1*S*S2**3+
     3   ((-12*Q1-16*M**2)*S**2+8*M**2*Q1*S)*S2**2+(12*Q1*S**3+(24*Q1**2
     4   -16*M**2*Q1)*S**2+24*Q1**3*S)*S2)*UK+16*M**2*Q1*S**2*S2**2-16*M
     5   **2*Q1*S**3*S2)*W2**3+((2*Q1*S*S2-8*M**2*Q1**2)*UK**4+((-6*Q1*S
     6   **2+(8*M**2*Q1-12*Q1**2)*S+16*M**2*Q1**2)*S2-16*M**2*Q1**2*S)*U
     7   K**3+((-12*M**2*S**2-8*M**2*Q1**2)*S2**2+(6*Q1*S**3+(24*Q1**2-1
     8   6*M**2*Q1)*S**2+(24*Q1**3-8*M**2*Q1**2)*S)*S2-24*M**2*Q1**2*S**
     9   2)*UK**2+(2*Q1*S*S2**4+(8*M**2*Q1*S-6*Q1*S**2)*S2**3+(6*Q1*S**3
     :   +(-8*M**2*Q1-16*M**4)*S**2)*S2**2+(-4*Q1*S**4+(-12*Q1**2-16*M**
     ;   2*Q1)*S**3+(-24*Q1**3-8*M**2*Q1**2)*S**2-16*Q1**4*S)*S2-16*M**2
     <   *Q1**2*S**3)*UK-8*M**2*Q1**2*S**2*S2**2+16*M**2*Q1**2*S**3*S2-8
     =   *M**2*Q1**2*S**4)*W2**2+((-2*Q1*S**2-4*Q1**2*S)*S2*UK**4+((6*Q1
     >   **2*S-4*M**2*S**2)*S2**2+((6*Q1**2-4*M**2*Q1)*S**2+(12*Q1**3-16
     ?   *M**2*Q1**2+16*M**4*Q1)*S-16*M**2*Q1**3)*S2)*UK**3+(-6*Q1**2*S*
     @   S2**3+((-12*M**2*Q1-16*M**4)*S**2+(-12*Q1**3-8*M**2*Q1**2-16*M*
     1   *4*Q1)*S+16*M**2*Q1**3)*S2**2+(-2*Q1*S**4+(-6*Q1**2-4*M**2*Q1)*
     2   S**3+(-12*Q1**3-16*M**2*Q1**2+16*M**4*Q1)*S**2+(-16*Q1**4-16*M*
     3   *2*Q1**3)*S)*S2)*UK**2+(2*Q1**2*S*S2**4+(6*Q1**3+8*M**2*Q1**2+1
     4   6*M**4*Q1)*S*S2**3+((8*Q1**4+8*M**2*Q1**3)*S-16*M**4*Q1*S**2)*S
     5   2**2+(2*Q1**2*S**4+(6*Q1**3+8*M**2*Q1**2+16*M**4*Q1)*S**3+(8*Q1
     6   **4+8*M**2*Q1**3)*S**2+8*Q1**5*S)*S2)*UK)*W2+(-4*M**2*Q1*S**3+(
     7   -12*M**2*Q1**2-16*M**4*Q1-16*M**6)*S**2+(-16*M**2*Q1**3-16*M**4
     8   *Q1**2)*S-8*M**2*Q1**4)*S2**2*UK**2)/(Q1**2*S**2*S2**2*UK**2*W2
     9   **2)
      TR21 = -(8*Q1C*S*S2*UK*W1**5+(8*Q1C*S*S2*UK**2+(8*Q1C*S*S2**2+(-16
     1   *Q1C*S**2-16*Q1C**2*S)*S2)*UK-8*M**2*S**2*S2**2)*W1**4+(6*Q1C*S
     2   *S2*UK**3+((8*M**2*Q1C-24*Q1C**2)*S-12*Q1C*S**2)*S2*UK**2+(6*Q1
     3   C*S*S2**3+((-12*Q1C-16*M**2)*S**2+8*M**2*Q1C*S)*S2**2+(12*Q1C*S
     4   **3+(24*Q1C**2-16*M**2*Q1C)*S**2+24*Q1C**3*S)*S2)*UK+16*M**2*Q1
     5   C*S**2*S2**2-16*M**2*Q1C*S**3*S2)*W1**3+((2*Q1C*S*S2-8*M**2*Q1C
     6   **2)*UK**4+((-6*Q1C*S**2+(8*M**2*Q1C-12*Q1C**2)*S+16*M**2*Q1C**
     7   2)*S2-16*M**2*Q1C**2*S)*UK**3+((-12*M**2*S**2-8*M**2*Q1C**2)*S2
     8   **2+(6*Q1C*S**3+(24*Q1C**2-16*M**2*Q1C)*S**2+(24*Q1C**3-8*M**2*
     9   Q1C**2)*S)*S2-24*M**2*Q1C**2*S**2)*UK**2+(2*Q1C*S*S2**4+(8*M**2
     :   *Q1C*S-6*Q1C*S**2)*S2**3+(6*Q1C*S**3+(-8*M**2*Q1C-16*M**4)*S**2
     ;   )*S2**2+(-4*Q1C*S**4+(-12*Q1C**2-16*M**2*Q1C)*S**3+(-24*Q1C**3-
     <   8*M**2*Q1C**2)*S**2-16*Q1C**4*S)*S2-16*M**2*Q1C**2*S**3)*UK-8*M
     =   **2*Q1C**2*S**2*S2**2+16*M**2*Q1C**2*S**3*S2-8*M**2*Q1C**2*S**4
     >   )*W1**2+((-2*Q1C*S**2-4*Q1C**2*S)*S2*UK**4+((6*Q1C**2*S-4*M**2*
     ?   S**2)*S2**2+((6*Q1C**2-4*M**2*Q1C)*S**2+(12*Q1C**3-16*M**2*Q1C*
     @   *2+16*M**4*Q1C)*S-16*M**2*Q1C**3)*S2)*UK**3+(-6*Q1C**2*S*S2**3+
     1   ((-12*M**2*Q1C-16*M**4)*S**2+(-12*Q1C**3-8*M**2*Q1C**2-16*M**4*
     2   Q1C)*S+16*M**2*Q1C**3)*S2**2+(-2*Q1C*S**4+(-6*Q1C**2-4*M**2*Q1C
     3   )*S**3+(-12*Q1C**3-16*M**2*Q1C**2+16*M**4*Q1C)*S**2+(-16*Q1C**4
     4   -16*M**2*Q1C**3)*S)*S2)*UK**2+(2*Q1C**2*S*S2**4+(6*Q1C**3+8*M**
     5   2*Q1C**2+16*M**4*Q1C)*S*S2**3+((8*Q1C**4+8*M**2*Q1C**3)*S-16*M*
     6   *4*Q1C*S**2)*S2**2+(2*Q1C**2*S**4+(6*Q1C**3+8*M**2*Q1C**2+16*M*
     7   *4*Q1C)*S**3+(8*Q1C**4+8*M**2*Q1C**3)*S**2+8*Q1C**5*S)*S2)*UK)*
     8   W1+(-4*M**2*Q1C*S**3+(-12*M**2*Q1C**2-16*M**4*Q1C-16*M**6)*S**2
     9   +(-16*M**2*Q1C**3-16*M**4*Q1C**2)*S-8*M**2*Q1C**4)*S2**2*UK**2)
     :   /(Q1C**2*S**2*S2**2*UK**2*W1**2)
      T2R1 = ((2*Q1C*Q2C*S2*TK**2+(4*Q1C**2*Q2C-2*Q1C*Q2C**2)*S2*TK+8*M*
     1   *2*Q1C**2*Q2C**2)*UK**4+((4*M**2*Q2C*S2**2+(6*Q1C*Q2C**2+(4*M**
     2   2*Q1C-6*Q1C**2)*Q2C)*S2)*TK**2+(-6*Q1C**2*Q2C*S2**2+(-6*Q1C*Q2C
     3   **3+(12*Q1C**2-8*M**2*Q1C)*Q2C**2+(-12*Q1C**3+16*M**2*Q1C**2-16
     4   *M**4*Q1C)*Q2C)*S2+16*M**2*Q1C**2*Q2C**2)*TK+(16*M**2*Q1C**3*Q2
     5   C-16*M**2*Q1C**2*Q2C**2)*S2)*UK**3+(2*Q1C*Q2C*S2*TK**4+(4*M**2*
     6   Q1C*S2**2+((6*Q1C**2+4*M**2*Q1C)*Q2C-6*Q1C*Q2C**2)*S2)*TK**3+((
     7   12*M**2*Q2C**2+(12*M**2*Q1C+16*M**4)*Q2C+12*M**2*Q1C**2+16*M**4
     8   *Q1C+16*M**6)*S2**2+(12*Q1C*Q2C**3+(16*M**2*Q1C-24*Q1C**2)*Q2C*
     9   *2+(12*Q1C**3+16*M**2*Q1C**2-16*M**4*Q1C)*Q2C)*S2+24*M**2*Q1C**
     :   2*Q2C**2)*TK**2+(6*Q1C**2*Q2C*S2**3+((12*Q1C**3+8*M**2*Q1C**2+1
     ;   6*M**4*Q1C)*Q2C+16*M**2*Q1C**3+16*M**4*Q1C**2)*S2**2+(-8*Q1C*Q2
     <   C**4+(24*Q1C**2-8*M**2*Q1C)*Q2C**3+(8*M**2*Q1C**2-24*Q1C**3)*Q2
     =   C**2+(16*Q1C**4+16*M**2*Q1C**3)*Q2C)*S2)*TK+(8*M**2*Q1C**2*Q2C*
     >   *2-16*M**2*Q1C**3*Q2C+8*M**2*Q1C**4)*S2**2)*UK**2+((4*Q1C*Q2C**
     ?   2-2*Q1C**2*Q2C)*S2*TK**4+(-6*Q1C*Q2C**2*S2**2+(-12*Q1C*Q2C**3+(
     @   12*Q1C**2+16*M**2*Q1C)*Q2C**2+(-6*Q1C**3-8*M**2*Q1C**2-16*M**4*
     1   Q1C)*Q2C)*S2+16*M**2*Q1C**2*Q2C**2)*TK**3+(6*Q1C*Q2C**2*S2**3+(
     2   (12*Q1C+16*M**2)*Q2C**3+(8*M**2*Q1C+16*M**4)*Q2C**2+16*M**4*Q1C
     3   *Q2C)*S2**2+(16*Q1C*Q2C**4+(16*M**2*Q1C-24*Q1C**2)*Q2C**3+(24*Q
     4   1C**3+8*M**2*Q1C**2)*Q2C**2+(-8*Q1C**4-8*M**2*Q1C**3)*Q2C)*S2)*
     5   TK**2+((-2*Q1C*Q2C**2-2*Q1C**2*Q2C)*S2**4+(-6*Q1C*Q2C**3-8*M**2
     6   *Q1C*Q2C**2+(-6*Q1C**3-8*M**2*Q1C**2-16*M**4*Q1C)*Q2C)*S2**3+(-
     7   8*Q1C*Q2C**4-8*M**2*Q1C*Q2C**3+(-8*Q1C**4-8*M**2*Q1C**3)*Q2C)*S
     8   2**2+(-8*Q1C*Q2C**5+16*Q1C**2*Q2C**4-24*Q1C**3*Q2C**3+16*Q1C**4
     9   *Q2C**2-8*Q1C**5*Q2C)*S2)*TK)*UK+8*M**2*Q1C**2*Q2C**2*TK**4+(16
     :   *M**2*Q1C*Q2C**3-16*M**2*Q1C**2*Q2C**2)*S2*TK**3+(8*M**2*Q2C**4
     ;   -16*M**2*Q1C*Q2C**3+8*M**2*Q1C**2*Q2C**2)*S2**2*TK**2)/(Q1C**2*
     <   Q2C**2*S2**2*TK**2*UK**2)
      T21R = -(8*Q2C*S*S2*TK*W2**5+(8*Q2C*S*S2*TK**2+(8*Q2C*S*S2**2+(-16
     1   *Q2C*S**2-16*Q2C**2*S)*S2)*TK-8*M**2*S**2*S2**2)*W2**4+(6*Q2C*S
     2   *S2*TK**3+((8*M**2*Q2C-24*Q2C**2)*S-12*Q2C*S**2)*S2*TK**2+(6*Q2
     3   C*S*S2**3+((-12*Q2C-16*M**2)*S**2+8*M**2*Q2C*S)*S2**2+(12*Q2C*S
     4   **3+(24*Q2C**2-16*M**2*Q2C)*S**2+24*Q2C**3*S)*S2)*TK+16*M**2*Q2
     5   C*S**2*S2**2-16*M**2*Q2C*S**3*S2)*W2**3+((2*Q2C*S*S2-8*M**2*Q2C
     6   **2)*TK**4+((-6*Q2C*S**2+(8*M**2*Q2C-12*Q2C**2)*S+16*M**2*Q2C**
     7   2)*S2-16*M**2*Q2C**2*S)*TK**3+((-12*M**2*S**2-8*M**2*Q2C**2)*S2
     8   **2+(6*Q2C*S**3+(24*Q2C**2-16*M**2*Q2C)*S**2+(24*Q2C**3-8*M**2*
     9   Q2C**2)*S)*S2-24*M**2*Q2C**2*S**2)*TK**2+(2*Q2C*S*S2**4+(8*M**2
     :   *Q2C*S-6*Q2C*S**2)*S2**3+(6*Q2C*S**3+(-8*M**2*Q2C-16*M**4)*S**2
     ;   )*S2**2+(-4*Q2C*S**4+(-12*Q2C**2-16*M**2*Q2C)*S**3+(-24*Q2C**3-
     <   8*M**2*Q2C**2)*S**2-16*Q2C**4*S)*S2-16*M**2*Q2C**2*S**3)*TK-8*M
     =   **2*Q2C**2*S**2*S2**2+16*M**2*Q2C**2*S**3*S2-8*M**2*Q2C**2*S**4
     >   )*W2**2+((-2*Q2C*S**2-4*Q2C**2*S)*S2*TK**4+((6*Q2C**2*S-4*M**2*
     ?   S**2)*S2**2+((6*Q2C**2-4*M**2*Q2C)*S**2+(12*Q2C**3-16*M**2*Q2C*
     @   *2+16*M**4*Q2C)*S-16*M**2*Q2C**3)*S2)*TK**3+(-6*Q2C**2*S*S2**3+
     1   ((-12*M**2*Q2C-16*M**4)*S**2+(-12*Q2C**3-8*M**2*Q2C**2-16*M**4*
     2   Q2C)*S+16*M**2*Q2C**3)*S2**2+(-2*Q2C*S**4+(-6*Q2C**2-4*M**2*Q2C
     3   )*S**3+(-12*Q2C**3-16*M**2*Q2C**2+16*M**4*Q2C)*S**2+(-16*Q2C**4
     4   -16*M**2*Q2C**3)*S)*S2)*TK**2+(2*Q2C**2*S*S2**4+(6*Q2C**3+8*M**
     5   2*Q2C**2+16*M**4*Q2C)*S*S2**3+((8*Q2C**4+8*M**2*Q2C**3)*S-16*M*
     6   *4*Q2C*S**2)*S2**2+(2*Q2C**2*S**4+(6*Q2C**3+8*M**2*Q2C**2+16*M*
     7   *4*Q2C)*S**3+(8*Q2C**4+8*M**2*Q2C**3)*S**2+8*Q2C**5*S)*S2)*TK)*
     8   W2+(-4*M**2*Q2C*S**3+(-12*M**2*Q2C**2-16*M**4*Q2C-16*M**6)*S**2
     9   +(-16*M**2*Q2C**3-16*M**4*Q2C**2)*S-8*M**2*Q2C**4)*S2**2*TK**2)
     :   /(Q2C**2*S**2*S2**2*TK**2*W2**2)
      END


      subroutine qqbplanar(p1,ip1,p2,ip2,k,ik,k1,k2,m2,
     # t1r,t2r)
      implicit none
      real * 8 p1(4),p2(4),k(4),k1(4),k2(4)
      REAL * 8 s,tk,uk,q1,q2,q1c,q2c,w1,w2,m,s2,
     # m2,t1r,t2r
      real * 8 dotprod
      external dotprod
      integer ip1,ip2,ik
c Planar invariant squared amplitudes, summed over spins and color 
c for the planar lq lqb -> q qbar g process; misses a factor Ncolor^4 
c k1: quark momentum 
c k2: anti-quark momentum 
c p1: incoming light quark momentum 
c p2: incoming light antiquark momentum 
c k: radiated gluon momentum 
c 
c return values: 
c t1r: planar configuration p1,k,k1 
c t2r: planar configuration p2,k,k2 
c 
c    d(p1,p1)=0 
c    d(p2,p2)=0 
c    d(k,k)=0 
c    d(k1,k1)=m2 
c    d(k2,k2)=m2 
c    d(p1,p2)=s/2 
c    d(p1,k)=-tk/2 
c    d(p2,k)=-uk/2 
c    d(p1,k1)=-q1/2 
c    d(p2,k2)=-q2/2 
c    d(k1,k2)=(s2-2*m2)/2 
c    d(p1,k2)=-q1c/2 
c    d(p2,k1)=-q2c/2 
c    d(k,k1)=w1/2 
c    d(k,k2)=w2/2 
c 
c  Relations among invariants 
c 
      m=sqrt(m2)
      s=2*dotprod(p1,p2)*ip1*ip2
      tk=-2*dotprod(p1,k)*ip1*ik
      uk=-2*dotprod(p2,k)*ip2*ik
      q1=-2*dotprod(p1,k1)*ip1
      q2=-2*dotprod(p2,k2)*ip2
      s2=s+tk+uk 
      q1c=-s-tk-q1 
      q2c=-s-uk-q2 
      w1=-q1+q2-tk 
      w2=q1-q2-uk 
      T1R = -(4*S*S2*W1**4+(8*S*S2*TK+(-4*S**2-12*Q2*S)*S2)*W1**3+(8*M**
     1   2*TK**3+((8*S-16*M**2)*S2+16*M**2*S)*TK**2+((8*M**2-4*S)*S2**2+
     2   ((-20*Q2-12*M**2)*S-4*S**2)*S2+12*M**2*S**2)*TK+2*S*S2**3+(4*Q2
     3   +4*M**2)*S*S2**2+(2*S**3+(8*Q2+4*M**2)*S**2+16*Q2**2*S)*S2+4*M*
     4   *2*S**3)*W1**2+(4*S*S2*TK**3+(((8*M**2-12*Q2)*S+16*M**2*Q2)*S2-
     5   4*S*S2**2)*TK**2+(2*S*S2**3+(8*Q2*S-16*M**2*Q2)*S2**2+(2*S**3+(
     6   4*Q2+12*M**2)*S**2+(16*Q2**2+16*M**2*Q2)*S)*S2)*TK-2*Q2*S*S2**3
     7   +(-4*Q2**2-4*M**2*Q2)*S*S2**2+(-2*Q2*S**3+(-4*Q2**2-4*M**2*Q2)*
     8   S**2-8*Q2**3*S)*S2)*W1+(4*M**2*S**2+(8*M**2*Q2+8*M**4)*S+8*M**2
     9   *Q2**2)*S2**2*TK)/(S**2*S2**2*TK*W1**2)
      T2R = -(4*S*S2*W2**4+(8*S*S2*UK+(-4*S**2-12*Q1*S)*S2)*W2**3+(8*M**
     1   2*UK**3+((8*S-16*M**2)*S2+16*M**2*S)*UK**2+((8*M**2-4*S)*S2**2+
     2   ((-20*Q1-12*M**2)*S-4*S**2)*S2+12*M**2*S**2)*UK+2*S*S2**3+(4*Q1
     3   +4*M**2)*S*S2**2+(2*S**3+(8*Q1+4*M**2)*S**2+16*Q1**2*S)*S2+4*M*
     4   *2*S**3)*W2**2+(4*S*S2*UK**3+(((8*M**2-12*Q1)*S+16*M**2*Q1)*S2-
     5   4*S*S2**2)*UK**2+(2*S*S2**3+(8*Q1*S-16*M**2*Q1)*S2**2+(2*S**3+(
     6   4*Q1+12*M**2)*S**2+(16*Q1**2+16*M**2*Q1)*S)*S2)*UK-2*Q1*S*S2**3
     7   +(-4*Q1**2-4*M**2*Q1)*S*S2**2+(-2*Q1*S**3+(-4*Q1**2-4*M**2*Q1)*
     8   S**2-8*Q1**3*S)*S2)*W2+(4*M**2*S**2+(8*M**2*Q1+8*M**4)*S+8*M**2
     9   *Q1**2)*S2**2*UK)/(S**2*S2**2*UK*W2**2)
      END

      function ipick(y1,y2,y3,y4,y5,y6)
      implicit none
      integer ipick
      real * 8 y1,y2,y3,y4,y5,y6
      real * 8 t1,t2,t3,t4,t5,t6,r
      real * 8 random
      external random
      t1=y1
      t2=t1+y2
      t3=t2+y3
      t4=t3+y4
      t5=t4+y5
      t6=t5+y6
      r=t6*random()
      if(r.lt.t1) then
         ipick=1
      elseif(r.lt.t2) then
         ipick=2
      elseif(r.lt.t3) then
         ipick=3
      elseif(r.lt.t4) then
         ipick=4
      elseif(r.lt.t5) then
         ipick=5
      else
         ipick=6
      endif
      end



c     Random rotation subroutines
      subroutine randomrotate(ind)
      implicit none
      integer ind
      include 'LesHouches.h'
      real * 8 pres(5),vec(3),beta,r(3,3)
      logical sonof
      integer j
      beta=sqrt(pup(1,ind)**2+pup(2,ind)**2+pup(3,ind)**2)/pup(4,ind)
      vec(1)=pup(1,ind)/(beta*pup(4,ind))
      vec(2)=pup(2,ind)/(beta*pup(4,ind))
      vec(3)=pup(3,ind)/(beta*pup(4,ind))
      call uniformrot(r)
      do j=3,nup
         if(sonof(ind,j)) then
            call mboost5(1,vec,-beta,pup(:,j),pup(:,j))
            call matrixmultvec(r,pup(1:3,j))
            call mboost5(1,vec,beta,pup(:,j),pup(:,j))
         endif
      enddo
      end

      function sonof(m,k)
      implicit none
      logical sonof
      integer m,k
      include  'LesHouches.h'
      integer j,kcurr
      integer ngenerations
      parameter (ngenerations=4)
      kcurr=mothup(1,k)
      do j=1,ngenerations
         if(kcurr.eq.m) then
            sonof = .true.
            return
         endif
         kcurr = mothup(1,kcurr)
         if(kcurr.eq.0) then
            sonof = .false.
            return
         endif
      enddo
      sonof=.false.
      end


      subroutine mboost5(m,vec,beta,vin,vout)
c     boosts the m vectors vin(4,m) into the vectors vout(4,m) (that can
c     be the same) in the direction of vec(3) (|vec|=1) with velocity
c     beta.  Lorents convention: (t,x,y,z).
      implicit none
      integer m
      real * 8 vec(3),beta,vin(5,m),vout(5,m)
      real * 8 betav,gamma
      real * 8 vdotb
      integer ipart,idim
      gamma=1/sqrt(1-beta**2)
      do ipart=1,m
         vdotb=vin(1,ipart)*vec(1)
     #         +vin(2,ipart)*vec(2)+vin(3,ipart)*vec(3)
         do idim=1,3
            vout(idim,ipart)=vin(idim,ipart)
     #           +vec(idim)*((gamma-1)*vdotb
     #           +gamma*beta*vin(4,ipart))
         enddo
         vout(4,ipart)=gamma*(vin(4,ipart)+vdotb*beta)
         vout(5,ipart)=vin(5,ipart)
      enddo
      end


      subroutine matrixmultvec(r,v)
      implicit none
      real * 8 r(3,3),v(3),res(3)
      integer j
      do j=1,3
         res(j)=r(j,1)*v(1)+r(j,2)*v(2)+r(j,3)*v(3)
      enddo
      v = res
      end


      subroutine uniformrot(R)
      implicit none
c     Generate a uniformly distributed rotation
      real * 8 r(3,3)
      real * 8 pi
      parameter (pi=3.141592653589793d0)
      real * 8 costh,sinth,phi,gamma,sing,cosg,norm
      real * 8 random
      external random
      costh=2*random()-1
      sinth=sqrt(abs(1-costh**2))
      phi=2*pi*random()
c First axis in random direction
      r(1,1)=costh
      r(2,1)=sinth*sin(phi)
      r(3,1)=sinth*cos(phi)
c now pick a vector orthogonal to the first axis
      if(costh.gt.0.5d0) then
         norm=sqrt(r(1,1)**2+r(2,1)**2)
         r(1,2)=r(2,1)/norm
         r(2,2)=-r(1,1)/norm
         r(3,2)=0
      else
         norm=sqrt(r(2,1)**2+r(3,1)**2)
         r(1,2)=0
         r(2,2)=r(3,1)/norm
         r(3,2)=-r(2,1)/norm
      endif
c Now totate r(:,2) around r(:,1) of an arbitrary angle
      gamma = 2*pi * random()
      sing = sin(gamma)
      cosg = cos(gamma)
      call mrotate(r(:,1),sing,cosg,r(:,2))
c Last axis is cross product of 1 and 2
      r(1,3)=r(2,1)*r(3,2)-r(3,1)*r(2,2)
      r(2,3)=r(3,1)*r(1,2)-r(1,1)*r(3,2)
      r(3,3)=r(1,1)*r(2,2)-r(2,1)*r(1,2)
      end

      
