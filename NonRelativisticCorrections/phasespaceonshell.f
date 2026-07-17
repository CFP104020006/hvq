      subroutine s03to4(n,pin,pout)
      implicit none
      integer n
      real(8) pin(0:3,n), pout(1:4,n)
      pout(4,:) = pin(0,:)
      pout(1:3,:) = pin(1:3,:)
      end

      subroutine s4to03(n,pin,pout)
      implicit none
      integer n
      real(8) pin(4,n), pout(0:3,n)
      pout(0,:) = pin(4,:)
      pout(1:3,:) = pin(1:3,:)
      end

      subroutine phasespaceonshell4(onshellopt,n,topmass,pin,pout)
      implicit none
      integer onshellopt, n
      real(8) topmass, pin(4,n), pout(4,n)
      real(8) pin03(0:3,n), pout03(0:3,n)
      call s4to03(n, pin, pin03)
      call phasespaceonshell0(onshellopt,n,topmass,pin03,pout03)
      call s03to4(n, pout03, pout)
      end

      subroutine phasespaceonshell(n,topmass,pin,pout)
      implicit none
      integer n
      real(8) topmass, pin(0:3,n), pout(0:3,n)
c     pin is the momentum array where particles 3 and 4 have different masses.
c     the routine maps pin into a momentum pout where 3 and 4 have both mass topmass
      logical, save :: ini = .true.
      integer, save :: onshellopt
      real(8) powheginput
      if(ini) then
         ini = .false.
c     onshellopt = nint(powheginput('#onshellopt'))
         onshellopt = 1
      endif
      call phasespaceonshell0(onshellopt,n,topmass,pin,pout)
      end

      subroutine phasespaceonshell0(onshellopt,n,topmass,pin,pout0)
      implicit none
      integer onshellopt, n
      real(8) topmass, pin(0:3,n), pout0(0:3,n)
      real(8) beta(3), modbeta, pout(0:3,n), psave(0:3,n), psum(0:3), psumin(0:3), psumout(0:3), kr2, betacm
      integer j,k
c     pin is the momentum array where particles 3 and 4 have different masses.
c     the routine maps pin into a momentum pout where 3 and 4 have both the same mass.
c     If onshellopt /= 1 their mass is set to topmass. Otherwise the energies of the t and tbar
c     in the t-tbar rest frame are set equal to the average original energy
      pout=pin
c     Longitudinal boost to t-tbar longitudinal rest frame'
      betacm = (pout(3,3)+pout(3,4))/(pout(0,3)+pout(0,4))
      beta = (/0d0,0d0,-1d0/)
      call mboost(2,beta,betacm, pout(:,3:4), pout(:,3:4))
      psave= pout
c     Boost t tbar to their CM
      call boost2reson(pout(:,3)+pout(:,4),2, pout(:,3:4), pout(:,3:4))
      kr2= sum((pout(1:3,3))**2)
      if(onshellopt == 1) then
         pout(0,3:4) = (pout(0,3)+pout(0,4))/2
      else
         pout(0,3:4) = sqrt(kr2 + topmass**2)
      endif
      psum(0) = pout(0,3) + pout(0,4)
      psum(1:3) = psave(1:3,3)+psave(1:3,4)
c     We want to boost the top back so that their space momentum remains the same as in pin
      beta = psum(1:3)/sqrt(psum(0)**2+sum(psum(1:3)**2))
      modbeta=sqrt(beta(1)**2 + beta(2)**2 + beta(3)**2)
      if(modbeta /= 0) then
         call mboost(2,beta/modbeta, modbeta, pout(:,3:4), pout(:,3:4))
      endif
c     Now perform a longitudinal boost backward, so that the ttbar system has the same original
c     longitudinal momentum
      psum(0) = pout(0,3) + pout(0,4)
      betacm = (pin(3,3)+pin(3,4))/sqrt((pout(0,3) + pout(0,4))**2 + (pin(3,3)+pin(3,4))**2)
      beta = (/0d0,0d0,1d0/)
      call mboost(2,beta,betacm, pout(:,3:4), pout(:,3:4))
c     check 3-momentum conservation
      psumin = pout(:,1)+pout(:,2)
      psumout = sum(pout(:,3:n),2)
      if(sum(abs(psumin(1:3)-psumout(1:3))) > 1d-7) then
         write(*,*) 'phasespaceonshell: 3-mom sum does not check', sum(abs(psum))
      endif
      pout(:,1) = pin(:,1) * ( -(pin(3,2)*psumout(0)+pin(0,2)*((-pin(3,2))-pin(3,1)))/(pin(0
     1   ,2)*pin(3,1)-pin(0,1)*pin(3,2))  )
      pout(:,2) = pin(:,2) * ((pin(3,1)*psumout(0)+pin(0,1)*((-p
     2   in(3,2))-pin(3,1)))/(pin(0,2)*pin(3,1)-pin(0,1)*pin(3,2)))

      psumin = pout(:,1)+pout(:,2)
      psumout = sum(pout(:,3:n),2)
      if(sum(abs(psumin-psumout)) > 1d-7) then
         write(*,*) 'phasespaceonshell: 4-mom sum does not check', sum(abs(psum))
         write(*,*) psumin
         write(*,*) psumout
         write(*,*) pin(:,1)+pin(:,2)
      endif
      pout0 = pout
      end

      
      
