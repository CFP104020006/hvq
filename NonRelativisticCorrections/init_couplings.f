      subroutine init_couplings
      implicit none
      include 'pwhg_st.h'
      include 'pwhg_math.h'
      include 'nlegborn.h'
      include 'pwhg_flst.h'
      include 'pwhg_kn.h'
      real * 8 masswindow,qmass
      real * 8 powheginput
      external powheginput
      include 'keysForReweight.h'
      character(len=256) arg0
c     Print the name of the runing image
      call get_command_argument(0, arg0)
      write(*,*) '********************************************'
      write(*,*) '*** Executable name: <'//trim(adjustl(arg0))//'>'
      

      ithreshold = powheginput("#ithreshold")
      if(.not. ( (ithreshold <= 0) .or.
     1     (ithreshold >= 1 .and. ithreshold <= 6)   .or.
     2     (ithreshold >= 33 .and. ithreshold <= 35) .or.
     3     (ithreshold >= 50 .and. ithreshold <= 52) )  ) then
         write(*,*) ' add_threshold_terms: threshold=',ithreshold,
     1        ' not an option'
         call pwhg_exit(-1)
      endif
      thresholdEcut = powheginput("#thresholdEcut")
      if(thresholdEcut<0) thresholdEcut = 1
      fullSngOct = powheginput("#fullSngOct")

      alphathr = powheginput("#alphathr")
      alphathrscale = powheginput("#alphathrscale")

cccccc   INDEPENDENT QUANTITIES       
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c      ph_Wmass  = 80.398d0
c      ph_Wwidth =  2.141d0

c      ph_alphaem = 1d0/128.930d0
c      ph_sthw2 = 0.2312d0
c      ph_sthw2 = 0.23102d0

      end

