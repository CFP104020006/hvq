      subroutine born_phsp(xborn)
      implicit none
      include 'nlegborn.h'
      include 'pwhg_flst.h'
      include 'pwhg_kn.h'
      include 'pwhg_math.h'
      include 'virtualities.h'
      real * 8 xborn(ndiminteg-3),vec(3),beta, ptt(0:3)
      real * 8 tpvirt2,wpvirt2,tmvirt2,wmvirt2,cfac,ptest(0:3,4),topmass
      integer mu
      logical, save :: ini=.true.
      integer, save :: widths_corr
      real * 8 powheginput
      if(ini) then
         ini = .false.
         widths_corr = nint(powheginput('#widths_corr'))
         if(widths_corr < 0) widths_corr = 1
         if(widths_corr > 0) then
            write(*,*) "widths corrections on"
         else
            write(*,*) "widths corrections off"
         endif
      endif
c     Compute the virtualities of t, tbar, w, wbar
c     At born level this is zero
      call twvirts(xborn(ndiminteg-6:ndiminteg-3),
     1     tpvirt2,wpvirt2,tmvirt2,wmvirt2)
      tp_virt = sqrt(tpvirt2)
      tm_virt = sqrt(tmvirt2)
      wp_virt = sqrt(wpvirt2)
      wm_virt = sqrt(wmvirt2)
      kn_minmass = tp_virt + tm_virt
      kn_masses(3) = tp_virt
      kn_masses(4) = tm_virt
      kn_jacborn=1
      call x1x2phspace(kn_sbeams,kn_minmass,xborn(1),kn_xb1,kn_xb2,
     1     kn_sborn,kn_jacborn)
      kn_cmpborn(0,1)=sqrt(kn_sborn)/2
      kn_cmpborn(3,1)=kn_cmpborn(0,1)
      kn_cmpborn(0,2)=kn_cmpborn(0,1)
      kn_cmpborn(3,2)=-kn_cmpborn(0,1)
      call twobody0(xborn(3),kn_sborn,kn_masses(3),kn_masses(4),
     1     kn_cmpborn(0,3),kn_cmpborn(0,4),kn_jacborn)
      beta=(kn_xb1-kn_xb2)/(kn_xb1+kn_xb2)
      vec(1)=0
      vec(2)=0
      vec(3)=1
      call mboost(nlegborn-2,vec,beta,kn_cmpborn(0,3),kn_pborn(0,3))
      do mu=0,3
         kn_pborn(mu,1)=kn_xb1*kn_beams(mu,1)
         kn_pborn(mu,2)=kn_xb2*kn_beams(mu,2)
      enddo

c     The virtualities have been generated with the nominal width of the top
c     and the W. But the width really depends upon the offshellness, so we must
c     compute a correction factor

      if(widths_corr > 0) then
         kn_jacborn = kn_jacborn * widthsCorr()
      endif
      
      contains

      double precision function widthsCorr()
      implicit none
      include 'MEcoupl.inc'
      double precision gamma_wp, gamma_wm, gamma_tp, gamma_tm 
      gamma_wp = wwidth * wp_virt  / wmass
      gamma_wm = wwidth * wm_virt  / wmass
      gamma_tp = twidth * gamma_top(tp_virt, wp_virt, bmass)/gamma_top(tmass, wmass, bmass)
      gamma_tm = twidth * gamma_top(tm_virt, wm_virt, bmass)/gamma_top(tmass, wmass, bmass)
      widthsCorr = widthCorr(wmass, wwidth, wp_virt, gamma_wp)
     1           * widthCorr(wmass, wwidth, wm_virt, gamma_wm)
     2           * widthCorr(tmass, twidth, tp_virt, gamma_tp)
     3           * widthCorr(tmass, twidth, tm_virt, gamma_tm)
      end

      double precision function widthCorr(mass,width,virt,gamma)
      implicit none
      double precision mass,width,virt,gamma
c     One could also try virt**2 * gamma**2 instead of mass**2 * gamma**2 on the first line
      widthCorr = virt*gamma/((virt**2-mass**2)**2 + virt**2 * gamma**2)
     1        / (mass*width/((virt**2-mass**2)**2 + mass**2 * width**2))
      end
      
      double precision function gamma_top(mt, mW, mb)
      implicit none
      double precision, intent(in) :: mt, mW, mb
      double precision GF, Vtb
      PARAMETER (GF=1.1663787D-5)
      double precision :: xW, xb, lambda
      include 'MEcoupl.inc'
      Vtb = 1

! Dimensionless ratios
      xW = (mW/mt)
      xb = (mb/mt)

! Källén function: lambda(1, xW, xb)
      lambda = (1 - (xW + xb)**2)*(1-(xW-xb)**2)

      if (lambda .lt. 0.d0) then
         gamma_top = 0.d0
         return
      end if
!     two powers of tmass come from the yukawa, one comes from phase space, if one think to
!     the equivalent theorem; Alternatively, if we attach a decay blob to the W, it will
!     take the form g_munu k^2 - k_mu k_nu; the k factors on the top vertex yield an (on shell) tmass.
!     the phase space always yields mt.
      gamma_top = (GF * mt * tmass**2) / (8.d0 * 3.141592653589793d0 * sqrt(2.d0))
     1 * (Vtb**2)
     2     * sqrt(lambda) *
     3   (  (1-xw**2)*(1+2*xw**2)-xb**2*(2-xb**2-xw**2) )

c     check with chatgpt
      
c      write(86,*) (gamma_top/tmass**2*mt**2)/GAMMATOP(MT,MW,MB,VTB)

      end


      DOUBLE PRECISION FUNCTION GAMMATOP(MT,MW,MB,VTB)

      IMPLICIT NONE

      DOUBLE PRECISION MT,MW,MB,VTB
      DOUBLE PRECISION GF,PI
      DOUBLE PRECISION XW,XB,LAMBDA

      PARAMETER (GF=1.1663787D-5)
      PARAMETER (PI=3.14159265358979323846D0)

      XW = (MW/MT)**2
      XB = (MB/MT)**2

      LAMBDA = 1.D0 + XW*XW + XB*XB
     &        -2.D0*XW -2.D0*XB -2.D0*XW*XB

      IF (LAMBDA.LE.0.D0) THEN
         GAMMATOP = 0.D0
         RETURN
      ENDIF

      GAMMATOP = GF*MT**3
     &         /(8.D0*PI*DSQRT(2.D0))

      GAMMATOP = GAMMATOP*VTB**2
     &         *DSQRT(LAMBDA)
     &         *((1.D0-XB)**2
     &         +XW*(1.D0+XB)
     &         -2.D0*XW*XW)

      RETURN
      END
      
      end

      
      subroutine x1x2phspace(sbeams,minmass,xx,x1,x2,s,jac)
      implicit none
      real * 8 sbeams,minmass,xx(2),x1,x2,s,jac
      real * 8 taumin,tau,y
      taumin=minmass**2/sbeams
      tau=exp(log(taumin)*(1-xx(1)**2))
      jac=jac*tau*abs(log(taumin))*2*xx(1)
      s=sbeams*tau
      y=-(1-2*xx(2))*log(tau)/2
      jac=-jac*log(tau)
      x1=sqrt(tau)*exp(y)
      x2=tau/x1
      end

      subroutine twobody0(xx,s,m1,m2,p1,p2,jac)
      implicit none
      include "../include/pwhg_math.h"
      real * 8 xx(1),s,m1,m2,p1(0:3),p2(0:3),jac
      real * 8 k,m,ctheta,stheta
      m=sqrt(s)
      if(m.le.m1+m2) then
         jac=0
         return
      endif
      k=sqrt((m**2-(m1+m2)**2)*(m**2-(m1-m2)**2))/(2*m)
      ctheta=1-2*xx(1)
      stheta=sqrt(abs(1-ctheta**2))
      p1(3)=ctheta*k
      p1(1)=stheta*k
      p1(2)=0
      p2(1)=-p1(1)
      p2(2)=-p1(2)
      p2(3)=-p1(3)
      p1(0)=sqrt(m1**2+k**2)
      p2(0)=sqrt(m2**2+k**2)
      jac=jac/(8*pi)*k/p1(0)
      end

      subroutine set_fac_ren_scales(muf,mur)
      implicit none
      include 'nlegborn.h'
      include 'pwhg_flst.h'
      include 'pwhg_kn.h'
      real * 8 muf,mur
      logical ini
      data ini/.true./
      logical runningscales
      save runningscales
      real * 8 pt2
      real * 8 powheginput
      external powheginput
      if(ini) then
         if(powheginput('#fixedscale').eq.1) then
            runningscales=.false.
         else
            runningscales=.true.
         endif
      endif
      if (runningscales) then
         if (ini) then
            write(*,*) '****************************************'
            write(*,*) '****************************************'
            write(*,*) '**   mur=sqrt(pt^2+m^2)               **'
            write(*,*) '**   muf=sqrt(pt^2+m^2)  in bbar func.**'
            write(*,*) '****************************************'
            write(*,*) '****************************************'
            ini=.false.            
         endif
         pt2=(kn_pborn(0,3)**2-kn_pborn(3,3)**2+kn_pborn(0,4)**2-kn_pborn(3,4)**2)/2
         mur=sqrt(pt2)
         muf=mur
      else
         if (ini) then
            write(*,*) '***************************'
            write(*,*) '***************************'
            write(*,*) '**   mur=m               **'
            write(*,*) '**   muf=m  in bbar func.**'
            write(*,*) '***************************'
            write(*,*) '***************************'
            ini=.false.            
         endif
         muf=(kn_masses(3)+kn_masses(4))/2
         mur=muf
      endif
      end


