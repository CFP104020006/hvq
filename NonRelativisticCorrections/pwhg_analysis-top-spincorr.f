c  The next subroutines, open some histograms and prepare them 
c      to receive data 
c  You can substitute these  with your favourite ones
c  init   :  opens the histograms
c  topout :  closes them
c  pwhgfill  :  fills the histograms with data

      subroutine init_hist
      implicit none
      include  'LesHouches.h'
      include 'pwhg_math.h'

      integer icut
      character * 3 cut
      character * 2 evtype(3)
      character * 3 typ, charj
      integer itype, j
      evtype(1)='dt'            ! double top
      evtype(2)='st'            ! single top
      evtype(3)='nt'            ! no top
      
      
      call inihists


c     Cross section for mttb<350 and pstar < 50, bin1: total, bin2: singlet
      do itype = 1,3
         typ = evtype(itype)//'-'
         call bookupeqbins(typ//'sigthrATLAS',1d0,0d0,3d0)
         call bookupeqbins(typ//'sigthrATLASgg',1d0,0d0,3d0)
         call bookupeqbins(typ//'sigtotal',1d0,0d0,3d0)
         call bookupeqbins(typ//'sigtotalgg',1d0,0d0,3d0)
      enddo

      do itype = 1,3
         typ = evtype(itype)//'-'
         call bookupeqbins(typ//'sigmtt5',1d0,0d0,3d0)
         call bookupeqbins(typ//'sigmtt5gg',1d0,0d0,3d0)
      enddo


      call bookupeqbins('epem-chel-ATLAS',0.1d0,-1d0,1d0)

      call bookupeqbins('sigcuts-m1-chan-m1o3-m1-chel-m1o3',50d0,300d0,500d0)
      call bookupeqbins('sigcuts-m1-chan-m1o3-m1o3-chel-1o3',50d0,300d0,500d0)
      call bookupeqbins('sigcuts-m1-chan-m1o3-1o3-chel-1',50d0,300d0,500d0)
      
      call bookupeqbins('sigcuts-m1o3-chan-1o3-m1-chel-m1o3',50d0,300d0,500d0)
      call bookupeqbins('sigcuts-m1o3-chan-1o3-m1o3-chel-1o3',50d0,300d0,500d0)
      call bookupeqbins('sigcuts-m1o3-chan-1o3-1o3-chel-1',50d0,300d0,500d0)
      
      call bookupeqbins('sigcuts-1o3-chan-1-m1-chel-m1o3',50d0,300d0,500d0)
      call bookupeqbins('sigcuts-1o3-chan-1-m1o3-chel-1o3',50d0,300d0,500d0)
      call bookupeqbins('sigcuts-1o3-chan-1-1o3-chel-1',50d0,300d0,500d0)

c     mass of the top or antitop
      call bookupeqbins('tmass',1d0,100d0,300d0)      
      call bookupeqbins('atmass',1d0,100d0,300d0)      
c     mass of the W or antitop
      call bookupeqbins('wpmass',1d0,30d0,200d0)      
      call bookupeqbins('wmmass',1d0,30d0,200d0)      
c     mass of the pair
      do itype = 1,3
         typ = evtype(itype)//'-'      
         call bookupeqbins(typ//'mttbar',1d0,300d0,600d0)
         call bookupeqbins(typ//'mttbar-betaz',1d0,300d0,600d0)
c mass of the pair, large range
         call bookupeqbins(typ//'mttbarL',10d0,300d0,3000d0)
         call bookupeqbins(typ//'mttbarL-betaz',10d0,300d0,3000d0)
c mass of the pair, small range
         call bookupeqbins(typ//'mttbarS',0.2d0,335d0,360d0)
         call bookupeqbins(typ//'mttbarS-betaz',0.2d0,335d0,360d0)
      enddo
c     Top mass histograms at given antitop mass
      do j=1,50
         write(charj,'(i3)') j
         call bookupeqbins('mt-ma'//trim(adjustl(charj)),0.2d0,162.5d0,182.5d0)
      enddo
c     For cumputing the average of the scale at given mtt
      call bookupeqbins('Scalemttbar',1d0,300d0,600d0)
      call bookupeqbins('Scalemttbar-betaz',1d0,300d0,600d0)
c     D plot
      call bookupeqbins('Dplot',1d0,300d0,600d0)
      call bookupeqbins('Dplot-betaz',1d0,300d0,600d0)
c     Lepton correlation
      do icut = 0, 6
         write(cut,'(i3)') icut
         call bookupeqbins('epem-chel-'//trim(adjustl(cut)),0.1d0,-1d0,1d0)
         call bookupeqbins('epem-chan-'//trim(adjustl(cut)),0.1d0,-1d0,1d0)
         call bookupeqbins('sigmttcut-'//trim(adjustl(cut)),1d0,0d0,1d0)
      enddo
      call bookupeqbins('cms-mtt-cut',1d0,300d0,600d0)
      do icut = 0, 6
         write(cut,'(i3)') icut
         call bookupeqbins('epem-chel-gg-'//trim(adjustl(cut)),0.1d0,-1d0,1d0)
         call bookupeqbins('epem-chan-gg-'//trim(adjustl(cut)),0.1d0,-1d0,1d0)
         call bookupeqbins('sigmttcut-gg-'//trim(adjustl(cut)),1d0,0d0,1d0)
      enddo
      do icut = 0, 6
         write(cut,'(i3)') icut
         call bookupeqbins('epem-chel-qq-'//trim(adjustl(cut)),0.1d0,-1d0,1d0)
         call bookupeqbins('epem-chan-qq-'//trim(adjustl(cut)),0.1d0,-1d0,1d0)
         call bookupeqbins('sigmttcut-qq-'//trim(adjustl(cut)),1d0,0d0,1d0)
      enddo
      end



      subroutine analysis(dsig0)
      implicit none
      integer, parameter :: wdim=20
      real * 8 dsig0,dsig(wdim)
      include 'hepevt.h'
      include 'pwhg_math.h' 
      include  'LesHouches.h'
      logical ini
      data ini/.true./
      save ini
      integer icut,j,mjets
      real * 8 pjet(4),ppairttbar(4),ptt,yt,etat,pttbar,ytbar,etatbar,
     1     ptttbar,mttbar,yttbar,etattbar,ptjet,yjet,etajet,eep,cthep,
     1     phiep,eem,cthem,phiem,dphi,ptop0(4),em0(4),ep0(4),chel,chan,
     1     patop0(4), dtop(3), datop(3), c_hen, mtop, mw, mtop0, betaz,
     1     matop, pstar, mtoprec, matoprec,ptop(4),patop(4)
      integer ihep,it,itbar,iem,iep,ijet,mu,iwp,iwm,inu,ianu,ib,iab
      character * 6 whcprg      
      common/cwhcprg/whcprg
      data whcprg/'NLO   '/
      integer   maxjet
      parameter (maxjet=2048)
      real * 8  kt(maxjet),eta(maxjet),rap(maxjet),
     c    phi(maxjet),pj(4,maxjet)
      integer ibtag(maxjet),itags
      logical sonoftop
      external sonoftop
      character * 3 cut
      real * 8 ecut(0:6), scale
      real * 8 powheginput
      logical rectop
      logical ggev
      character * 3 typ, charj
      real * 8 rec_p_l(4),rec_p_n(4),rec_p_b(4),rec_m_l(4),rec_m_n(4),rec_m_b(4)
      logical discard
      
      call multi_plot_setup(dsig0,dsig,wdim)

      mtop0 = powheginput("qmass")

      it=0
      itbar=0
      iem=0
      iep=0
      ijet=0
      inu = 0
      ianu = 0
      ib = 0
      iab = 0
      if(whcprg.eq.'NLO'.or.whcprg.eq.'LHE') then
         do ihep=3,nhep
            if(idhep(ihep).eq.6) then
               it=ihep
            elseif(idhep(ihep).eq.-6) then
               itbar=ihep
            elseif(idhep(ihep).eq.11 .or. idhep(ihep).eq.13) then
               iem=ihep
            elseif(idhep(ihep).eq.-11 .or. idhep(ihep).eq.-13) then
               iep=ihep
            elseif(abs(idhep(ihep)).lt.6.or.idhep(ihep).eq.21) then
               ijet=ihep
               if(idhep(ihep).eq.5) then
                  ib = ihep
               elseif(idhep(ihep).eq.-5) then
                  iab = ihep
               endif
            elseif(idhep(ihep).eq.24) then
               iwp = ihep
            elseif(idhep(ihep).eq.-24) then
               iwm = ihep
            elseif(idhep(ihep).eq.12 .or. idhep(ihep).eq.14) then
               inu = ihep
            elseif(idhep(ihep).eq.-12 .or. idhep(ihep).eq.-14) then
               ianu = ihep
            endif
         enddo
         do mu=1,4
            pjet(mu)=phep(mu,ijet)
         enddo
      else
         do ihep=1,nhep
            if(isthep(ihep).eq.1) then
               if((idhep(ihep).eq.11 .or. idhep(ihep).eq.13) .and.sonoftop(ihep,j)) then
                  iem=ihep
                  itbar=j
               elseif((idhep(ihep).eq.-11 .or. idhep(ihep).eq.-13).and.sonoftop(ihep,j)) then
                  iep=ihep
                  it=j
               endif
            endif
         enddo
      endif

      if(iem*iep*inu*ianu*ib*iab == 0) then
         write(*,*) ' something wrong with the event, idhep=', idhep(1:nhep)
         write(*,*) 'iem,iep,inu,ianu,ib,iab',iem,iep,inu,ianu,ib,iab
         call exit(-1)
      endif

      if(powheginput("#oldRecAnalysis") == 1) then
         call recmasses(mtoprec,matoprec)
      else
         call getRecTop(discard,rec_p_l,rec_p_n,rec_p_b,rec_m_l,rec_m_n,rec_m_b)
         if(discard) return
         ptop = rec_p_l+rec_p_n+rec_p_b
         patop = rec_m_l+rec_m_n+rec_m_b
         mtoprec = sqrt(ptop(4)**2 - ptop(1)**2 - ptop(2)**2 - ptop(3)**2)
         matoprec = sqrt(patop(4)**2 - patop(1)**2 - patop(2)**2 - patop(3)**2)
      endif
         
      if(idhep(1) == 21 .and. idhep(2) == 21) then
         ggev = .true.
      else
         ggev = .false.
      endif

      if(abs(mtoprec-mtop0) < 15 .and. abs(matoprec-mtop0) < 15) then
         typ='dt-'              ! double top
      elseif(      (abs(mtoprec-mtop0) < 15 .and. abs(matoprec-mtop0) > 15)
     1        .or. (abs(mtoprec-mtop0) > 15 .and. abs(matoprec-mtop0) < 15)   ) then
         typ='st-'              ! single top
      else
         typ='nt-'
      endif


c     mass of the pair
      ppairttbar(:)=ptop + patop

c     This is the velocity of the ttbar system in the collisio frame;
c     Used in CMS analysis to suppress the qq channel
      betaz = ppairttbar(3)/ppairttbar(4)

c     mass of the top
      mtop = mtoprec
      call filld('tmass',mtop,dsig)
      matop = matoprec
      call filld('atmass',matop,dsig)
c
      if(matop > 162.5d0 .and. matop < 182.5d0) then
         j = floor((matop-162.5d0)/(182.5d0-162.5d0)*50) +1
         if(j >= 1 .and. j <= 50) then
            write(charj,'(i3)') j
            call filld('mt-ma'//trim(adjustl(charj)),mtop,dsig)
         else
            write(*,*) ' analysis: matop, j =',matop, j
         endif
      endif
c     mass of the w
      mw = sqrt(phep(4,iwp)**2 - phep(1,iwp)**2
     1 - phep(2,iwp)**2 - phep(3,iwp)**2)
      call filld('wpmass',mw,dsig)
      mw = sqrt(phep(4,iwm)**2 - phep(1,iwm)**2
     1 - phep(2,iwm)**2 - phep(3,iwm)**2)
      call filld('wmmass',mw,dsig)

      
      mttbar=sqrt(ppairttbar(4)**2
     1     -ppairttbar(1)**2-ppairttbar(2)**2-ppairttbar(3)**2)

      pstar = sqrt((mttbar**2-(mtop+matop)**2)*(mttbar**2-(mtop-matop)**2))/(2*mttbar)

      call filld(typ//'mttbar',mttbar,dsig)
      call filld(typ//'mttbarL',mttbar,dsig)
      call filld(typ//'mttbarS',mttbar,dsig)
      if(abs(betaz) < 0.9d0) then
         call filld(typ//'mttbar-betaz',mttbar,dsig)
         call filld(typ//'mttbarL-betaz',mttbar,dsig)
         call filld(typ//'mttbarS-betaz',mttbar,dsig)
      endif

      scale = sqrt(mtop**2+ptop(1)**2+ptop(2)**2)
      call filld('Scalemttbar',mttbar,dsig*scale)
      if(abs(betaz) < 0.9d0) then
         call filld('Scalemttbar-betaz',mttbar,dsig*scale)
      endif
      

c leptons may not be there, in case we are called by the NLO
c section
      if(iep.eq.0.or.iem.eq.0) return         

c     Correlation analysis. Boost to rest frame of ttbar pair
      call boost2reson4(ppairttbar,1,patop(:),patop0)
      call boost2reson4(ppairttbar,1,phep(:,iem),em0)
      call boost2reson4(patop0,1,em0,em0)
      call boost2reson4(ppairttbar,1,ptop,ptop0)
      call boost2reson4(ppairttbar,1,phep(:,iep),ep0)
      call boost2reson4(ptop0,1,ep0,ep0)
c chel corresponds to c_hel in CMS HIG-22-013
      chel = (em0(1)*ep0(1)+em0(2)*ep0(2)+em0(3)*ep0(3))
     1     /sqrt((em0(1)**2+em0(2)**2+em0(3)**2)*
     2     (ep0(1)**2+ep0(2)**2+ep0(3)**2))
c
c     Compute the projection on the singlet component;
c     multiply by 1/2 + 3/2*chel

      call filld(typ//'sigtotal',0.5d0,dsig)
      call filld(typ//'sigtotal',1.5d0,dsig*(0.5d0 + 1.5d0*chel))
      call filld(typ//'sigtotal',2.5d0,dsig*(0.5d0 - 1.5d0*chel))
      if(ggev) then
         call filld(typ//'sigtotalgg',0.5d0,dsig)
         call filld(typ//'sigtotalgg',1.5d0,dsig*(0.5d0 + 1.5d0*chel))
         call filld(typ//'sigtotalgg',2.5d0,dsig*(0.5d0 - 1.5d0*chel))
      endif
      

      if(mttbar < 350 .and. pstar < 50) then
         call filld('epem-chel-ATLAS', chel, dsig)
         call filld(typ//'sigthrATLAS',0.5d0,dsig)
         call filld(typ//'sigthrATLAS',1.5d0,dsig*(0.5d0 + 1.5d0*chel))
         call filld(typ//'sigthrATLAS',2.5d0,dsig*(0.5d0 - 1.5d0*chel))
         if(ggev) then
            call filld(typ//'sigthrATLASgg',0.5d0,dsig)
            call filld(typ//'sigthrATLASgg',1.5d0,dsig*(0.5d0 + 1.5d0*chel))
            call filld(typ//'sigthrATLASgg',2.5d0,dsig*(0.5d0 - 1.5d0*chel))
         endif
      endif

      if(mttbar < 350) then 
         call filld(typ//'sigmtt5',0.5d0,dsig)
         call filld(typ//'sigmtt5',1.5d0,dsig*(0.5d0 + 1.5d0*chel))
         call filld(typ//'sigmtt5',2.5d0,dsig*(0.5d0 - 1.5d0*chel))
         if(ggev) then
            call filld(typ//'sigmtt5gg',0.5d0,dsig)
            call filld(typ//'sigmtt5gg',1.5d0,dsig*(0.5d0 + 1.5d0*chel))
            call filld(typ//'sigmtt5gg',2.5d0,dsig*(0.5d0 - 1.5d0*chel))
         endif
      endif
      
      call filld('Scalemttbar-betaz',mttbar,dsig*scale)

c     Find direction parallel to top momentum
      dtop = ptop0(1:3)/sqrt(ptop0(1)**2 + ptop0(2)**2 + ptop0(3)**2)
      datop = patop0(1:3)/sqrt(patop0(1)**2 + patop0(2)**2 + patop0(3)**2)
c     dtop+datop should be zero!
      if(sum(abs(dtop+datop)) > 1d-7) then
         write(*,*) 'analysis: directions of t and tbar not opposite'
     1        //' in the ttbar rest frame!',sum(abs(dtop+datop))
      endif
c     compute chan: flip the sign of the component of em0 parallel to dtop
      em0(1:3) = em0(1:3) -
     1  2 * dtop * (dtop(1)*em0(1) + dtop(2)*em0(2) + dtop(3)*em0(3))
      chan = (em0(1)*ep0(1)+em0(2)*ep0(2)+em0(3)*ep0(3))
     1     /sqrt((em0(1)**2+em0(2)**2+em0(3)**2)*
     2     (ep0(1)**2+ep0(2)**2+ep0(3)**2))

      if( (-1 < chan .and. chan < -1d0/3) .and.  (-1 < chel .and. chel < -1d0/3) ) then
         call filld('sigcuts-m1-chan-m1o3-m1-chel-m1o3',mttbar,dsig)
      elseif( (-1 < chan .and. chan < -1d0/3) .and.  (-1d0/3 < chel .and. chel < 1d0/3) ) then
         call filld('sigcuts-m1-chan-m1o3-m1o3-chel-1o3',mttbar,dsig)
      elseif( (-1 < chan .and. chan < -1d0/3) .and.  (1d0/3 < chel .and. chel < 1) ) then
         call filld('sigcuts-m1-chan-m1o3-1o3-chel-1',mttbar,dsig)
      
      elseif( (-1d0/3 < chan .and. chan < 1d0/3) .and.  (-1 < chel .and. chel < -1d0/3) ) then
         call filld('sigcuts-m1o3-chan-1o3-m1-chel-m1o3',mttbar,dsig)
      elseif( (-1d0/3 < chan .and. chan < 1d0/3) .and.  (-1d0/3 < chel .and. chel < 1d0/3) ) then
         call filld('sigcuts-m1o3-chan-1o3-m1o3-chel-1o3',mttbar,dsig)
      elseif( (-1d0/3 < chan .and. chan < 1d0/3) .and.  (1d0/3 < chel .and. chel < 1) ) then
         call filld('sigcuts-m1o3-chan-1o3-1o3-chel-1',mttbar,dsig)
      
      elseif( (1d0/3 < chan .and. chan < 1) .and.  (-1 < chel .and. chel < -1d0/3) ) then
         call filld('sigcuts-1o3-chan-1-m1-chel-m1o3',mttbar,dsig)
      elseif( (1d0/3 < chan .and. chan < 1) .and.  (-1d0/3 < chel .and. chel < 1d0/3) ) then
         call filld('sigcuts-1o3-chan-1-m1o3-chel-1o3',mttbar,dsig)
      elseif( (1d0/3 < chan .and. chan < 1) .and.  (1d0/3 < chel .and. chel < 1) ) then
         call filld('sigcuts-1o3-chan-1-1o3-chel-1',mttbar,dsig)
      endif
c      if((chel > 1d0/3 .and. chel < 1)
c     1     .and. (chan < -1d0/3 .and. chan > -1) ) then
c         call filld('cms-mtt-cut',mttbar,dsig)
c      endif

      
      ecut(1) = 2*mtop0
      ecut(2) = ecut(1) + 5
      ecut(3) = 360d0
      ecut(4) = 380d0
      ecut(5) = 400d0
      ecut(6) = 1d6
      
      do icut = 0, 6
         write(cut,'(i3)') icut
         if(mttbar < ecut(icut)) then
            call filld('epem-chel-'//trim(adjustl(cut)), chel, dsig)
            call filld('sigmttcut-'//trim(adjustl(cut)), 0.5d0, dsig)
          endif
      enddo

      if(idhep(1) == 21 .and. idhep(2) == 21) then
         do icut = 0, 6
            write(cut,'(i3)') icut
            if(mttbar < ecut(icut)) then
               call filld('epem-chel-gg-'//trim(adjustl(cut)), chel, dsig)
               call filld('sigmttcut-gg-'//trim(adjustl(cut)), 0.5d0, dsig)
            endif
         enddo
      else
         do icut = 0, 6
            write(cut,'(i3)') icut
            if(mttbar < ecut(icut)) then
               call filld('epem-chel-qq-'//trim(adjustl(cut)), chel, dsig)
               call filld('sigmttcut-qq-'//trim(adjustl(cut)), 0.5d0, dsig)
            endif
         enddo
      endif

      call filld('Dplot',mttbar, -3*chel*dsig)
      if(abs(betaz) < 0.9d0) call filld('Dplot-betaz',mttbar, -3*chel*dsig)

      contains

      subroutine recmasses(mtop, matop)
      implicit none
      double precision mtop, matop

      ptop  = phep(1:4,iep) +  phep(1:4,inu) +  phep(1:4,ib)
      patop = phep(1:4,iem) +  phep(1:4,ianu) +  phep(1:4,iab)

      mtop = sqrt(ptop(4)**2 - ptop(1)**2 - ptop(2)**2 - ptop(3)**2)
      matop = sqrt(patop(4)**2 - patop(1)**2 - patop(2)**2 - patop(3)**2)

      if(abs(mtop - phep(5,it))/mtop > 1d-6 .or. abs(matop - phep(5,itbar))/matop > 1d-6) then
c         write(*,*) ' reconstructed top mass differs from mc top mass '
c         write(*,*) 'mtop, phep(5,it), matop, phep(5,itbar)',
c     1        mtop, phep(5,it), matop, phep(5,itbar)
      endif
      
      end

      end

      
      logical function sonoftop(j,jtop)
      implicit none
      integer j,jtop
      include   'hepevt.h'
      integer jcurr
      logical bhadr
      jcurr=j
c     This only happens in parton level analysis
 1    continue
      if(abs(idhep(jcurr)).eq.6) then
         sonoftop=.true.
         jtop=jcurr
         return
      endif
      jcurr=jmohep(1,jcurr)
      if(idhep(jcurr).eq.0) then
         sonoftop=.false.
         jtop=0
         return
      endif
      goto 1
      end


