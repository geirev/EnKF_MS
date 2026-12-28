module m_pertE
   implicit none
   private
   public :: pertE, observation_covariance
contains
! Draw errors in observation order. Different times and model components are independent.
subroutine pertE(E,obs,center)
   use mod_dimensions, only: nx
   use mod_observation, only: observation
   use m_pseudo1D, only: pseudo1D
   use m_random, only: random
   use m_readinfile, only: covmodel,rd,dx
   real, intent(out) :: E(:,:)
   type(observation), intent(in) :: obs(:)
   logical, intent(in) :: center
   real, allocatable :: field(:,:), block(:,:)
   integer i,j,k,n,m,last
   n=size(E,2)
   m=size(obs)
   if (size(E,1)/=m .or. n<1) error stop 'pertE: invalid dimensions'
   i=1
   do while(i<=m)
      last=i
      do while(last<m)
         if (obs(last+1)%tloc/=obs(i)%tloc .or. obs(last+1)%observed/=obs(i)%observed) exit
         last=last+1
      enddo
      select case(trim(covmodel))
      case('diagonal')
         allocate(block(last-i+1,n))
         call random(block,size(block))
         E(i:last,:)=block
         deallocate(block)
      case('gaussian')
         allocate(field(nx,n))
         call pseudo1D(field,nx,n,rd,dx,nx)
         do j=i,last
            E(j,:)=field(obs(j)%xloc,:)
         enddo
         deallocate(field)
      case default
         error stop 'pertE: invalid covariance model'
      end select
      do k=i,last
         E(k,:)=sqrt(obs(k)%var)*E(k,:)
         if (center) E(k,:)=E(k,:)-sum(E(k,:))/real(n)
      enddo
      i=last+1
   enddo
end subroutine

! Exact covariance of the periodic pseudo1D spectrum (same rx/dx convention).
subroutine observation_covariance(obs,R)
   use mod_dimensions, only: nx
   use mod_observation, only: observation
   use m_readinfile, only: covmodel,rd,dx
   type(observation), intent(in) :: obs(:)
   real, intent(out) :: R(size(obs),size(obs))
   real :: power(0:nx/2),corr(0:nx-1),pi
   integer i,j,k,d
   R=0.0
   if (trim(covmodel)=='gaussian') then
      pi=acos(-1.0)
      do k=0,nx/2
         power(k)=exp(-(pi*(rd/dx)*real(k)/real(nx))**2)
         if (k>0 .and. 2*k/=nx) power(k)=2.0*power(k)
      enddo
      power=power/sum(power)
      do d=0,nx-1
         corr(d)=0.0
         do k=0,nx/2
            corr(d)=corr(d)+power(k)*cos(2.0*pi*real(k)*real(d)/real(nx))
         enddo
      enddo
      corr(0)=1.0
   endif
   do j=1,size(obs)
      R(j,j)=obs(j)%var
      if (trim(covmodel)/='gaussian') cycle
      do i=1,j-1
         if (obs(i)%observed/=obs(j)%observed .or. obs(i)%tloc/=obs(j)%tloc) cycle
         d=abs(obs(i)%xloc-obs(j)%xloc)
         R(i,j)=sqrt(obs(i)%var*obs(j)%var)*corr(d)
         R(j,i)=R(i,j)
      enddo
   enddo
end subroutine
end module
