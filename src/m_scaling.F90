module m_scaling
   implicit none
   private
   public :: covariance_factor, whiten, normalize_rows
contains
! R=L*L^T; no silent regularization of a singular assumed covariance.
subroutine covariance_factor(R)
   real, contiguous, intent(inout) :: R(:,:)
   integer n,info
   n=size(R,1)
   if (size(R,2)/=n) error stop 'covariance_factor: invalid dimensions'
   call dpotrf('L',n,R,n,info)
   if (info/=0) error stop 'observation covariance is not positive definite'
end subroutine

subroutine whiten(X,sigma,L)
   real, contiguous, intent(inout) :: X(:,:)
   real, intent(in) :: sigma(:)
   real, allocatable, intent(in) :: L(:,:)
   integer i,m,n
   m=size(X,1)
   n=size(X,2)
   if (size(sigma)/=m) error stop 'whiten: invalid dimensions'
   if (allocated(L)) then
      call dtrsm('L','L','N','N',m,n,1.0,L,m,X,m)
   else
      if (any(sigma<=0.0)) error stop 'whiten: nonpositive standard deviation'
      do i=1,m
         X(i,:)=X(i,:)/sigma(i)
      enddo
   endif
end subroutine

! Preserve the old analysis row scaling for covariance/low-rank modes.
subroutine normalize_rows(R,S,E,D,innov)
   real, intent(inout) :: R(:,:),S(:,:),E(:,:),D(:,:),innov(:)
   real :: sigma(size(R,1))
   integer i
   do i=1,size(R,1)
      if (R(i,i)<=0.0) error stop 'normalize_rows: nonpositive variance'
      sigma(i)=sqrt(R(i,i))
   enddo
   do i=1,size(R,1)
      R(i,:)=R(i,:)/sigma(i)
      R(:,i)=R(:,i)/sigma(i)
      S(i,:)=S(i,:)/sigma(i)
      E(i,:)=E(i,:)/sigma(i)
      D(i,:)=D(i,:)/sigma(i)
      innov(i)=innov(i)/sigma(i)
   enddo
end subroutine
end module
