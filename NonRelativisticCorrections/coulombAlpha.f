      real(8) function coulombAlpha(q2,lambda5MSB,nf) result(as)
      implicit none
      include 'pwhg_math.h'
      include 'keysForReweight.h'
      real(8) q2, lambda5MSB
      integer nf
      integer nfl
      real(8) q, pwhg_alphas, powheginput
      logical, save :: ini = .true., effAlpha
      if(ini) then
         ini = .false.
         effAlpha = powheginput("#effAlpha") /= 0
         if(effAlpha) then
            write(*,*) 'Using the effective alphas for the Coulomb potential'
         endif
         coulombScaleFact = powheginput("#coulombScaleFact")
         if(coulombScaleFact < 0) coulombScaleFact = 1
         write(*,*) 'Using scale factor ',coulombScaleFact,
     c    'for alphas for the Coulomb potential'
      endif
      as = pwhg_alphas(q2*coulombScaleFact**2,lambda5MSB,nf)
      if(effAlpha) then
         q=sqrt(q2)
         if(q>4.75d0) then
            nfl = 5
         elseif(q>1.5d0) then
            nfl = 4
         else
            nfl = 3
         endif
         as = as * (1 + (31d0/3-10d0/9*nfl)*as/(4*pi))
      endif
      end
