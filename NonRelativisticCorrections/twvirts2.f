
      subroutine twvirts(ran,
     #     tpvirt2,wpvirt2,tmvirt2,wmvirt2)
c Computes the random virtualities for t+, t-, W+ and W-, according to
c their breit-Wigner shape, to phase space, and to (small) luminosity changes
c due to t and tbar going off the pole mass. The scheme adopted here is that
c the relative 3-momentum of the top in the t-tbar rest system, and the
c 3 momentum of the radiated light parton (if any) in the partonic CM system
c are kept fixed.
c Input:
c krtop2: relative 3-momentum squared of t (i.e. t momentum in t+ t- rest frame
c kpair:  t+ t- total 3-momentum in partonic CM system
c tpvirt2,wpvirt2,tmvirt2,wmvirt2: t+,W+,t-,W- virtualities squared
c The values of the top and W mass and widths, and the value of the b mass,
c are taken from the MEcoupl.inc common blocks.
      implicit none
      include 'MEcoupl.inc'
      real * 8 ran(4),
     #     tpvirt2,wpvirt2,tmvirt2,wmvirt2,cfac
      real * 8 tpvirt,tmvirt,wpvirt,wmvirt
      integer j
      integer, parameter :: maxmisscount=100000
      real * 8 pi
      parameter (pi=3.141592653589793d0)
      real * 8 mass,gam,tmp

c First get virtualities according to Lorentian;
c avoid too extreme values
      tpvirt2=virt2(ran(1), tmass, twidth, (bmass + 2d0)**2, (2*tmass)**2)
c     if(sqrt(tpvirt2).lt.sqrt(wmass2)+bmass.or.tpvirt2.gt.2*tmass2) goto 1
      tpvirt=sqrt(tpvirt2)
      tmvirt2=virt2(ran(2), tmass, twidth, (bmass + 2d0)**2, (2*tmass)**2)
c      if(sqrt(tmvirt2).lt.sqrt(wmass2)+bmass.or.tmvirt2.gt.2*tmass2) goto 1
      tmvirt=sqrt(tmvirt2)
c     the -6 is to make room for a b quark
      wpvirt2=virt2(ran(3), wmass, wwidth, (2d0)**2, (min(tpvirt - bmass, 2*wmass))**2)
      wpvirt=sqrt(wpvirt2)
      wmvirt2=virt2(ran(4), wmass, wwidth, (2d0)**2, (min(tmvirt - bmass, 2*wmass))**2)
      wmvirt=sqrt(wmvirt2)

      contains

      real(8) function virt2(x,m,gamma,Smin,Smax) result(S)
      real(8) :: x,m,gamma,Smin,Smax
!     Parameters (example values)
      real * 8 y_min, y_max, y

      y_min = atan((Smin - m*m)/(m*gamma))
      y_max = atan((Smax - m*m)/(m*gamma))

! Map uniform random number into arctan space
      y = y_min + (y_max - y_min)*x
      
! Inverse transform
      S = m*m + m*gamma * tan(y)

      end

      end


      
