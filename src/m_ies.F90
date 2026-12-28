module m_ies
contains
subroutine ies(Y,D,W,nrens,nrobs,steplength,mode_analysis,truncation)
   use mod_anafunc       ! from EnKF_analysis
   implicit none
   integer, intent(in) :: nrens            ! Number of realizations
   integer, intent(in) :: nrobs            ! Number of measurements
   real, intent(in)    :: Y(nrobs,nrens)   ! Ensemble of predicted measurements
   real, intent(in)    :: D(nrobs,nrens)   ! Ensemble of perturbed measurements D=d+E
   real, intent(inout) :: W(nrens,nrens)   ! Coefficient matrix
   real, intent(in)    :: steplength       ! Steplength in update
   integer, intent(in) :: mode_analysis    !

   integer i
   real :: DB(nrobs,nrens)     ! D work array
   real :: YB(nrobs,nrens)     ! Y work array
   real :: E(nrobs,nrens)      ! E
   real :: S(nrobs,nrens)      ! Y*PI
   real :: H(nrobs,nrens)      ! D-Y
   real :: Omega(nrens,nrens)  ! I+W*PI
   real :: X5(nrens,nrens)

   real, allocatable :: Z(:,:)
   real, allocatable :: X3(:,:)
   real, allocatable :: eig(:)

   real, intent(in) :: truncation
   real :: OmegaT(nrens,nrens),ST(nrens,nrobs)

   integer ipiv(nrens),info
   integer nrmin

   YB=Y
   DB=D

! Y = Y*PI
   S=proj(YB,nrobs,nrens)

! Remember AA projection for n < N-1

! Omega = I + W*PI
   Omega=proj(W,nrens,nrens)
   do i=1,nrens
      Omega(i,i)=Omega(i,i)+1.0
   enddo

! Solve Omega^T*S^T = Y^T for S
   OmegaT=transpose(Omega)
   ST=transpose(S)
   call dgesv(nrens,nrobs,OmegaT,nrens,ipiv,ST,nrens,info)
   if (info/=0) error stop 'IES: DGESV failed'
   S=transpose(ST)

! H = S*W + D - Y
   H=DB-YB

! H=H+matmul(S,W)
   call dgemm('N','N',nrobs,nrens,nrens,1.0,S,nrobs,W,nrens,1.0,H,nrobs)

   if (mode_analysis == 10) then
      S=sqrt(real(nrens-1))*S
      call exact_diag_inversion(S,H,X5,nrens,nrobs)
      ! Library returns I + W/sqrt(N-1), not the coefficient W.
      do i=1,nrens
         X5(i,i)=X5(i,i)-1.0
      enddo
      X5=sqrt(real(nrens-1))*X5

   elseif (mode_analysis == 13) then
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! X5=S'*(S*S'+E*E')^+*H
      nrmin=min(nrobs,nrens)
      allocate(eig(nrmin))
      allocate(Z(nrobs,nrmin))
      allocate(X3(nrobs,nrens))
! E = D*PI
      E=proj(DB,nrobs,nrens)

      call lowrankE(S,E,nrobs,nrens,nrmin,Z,eig,truncation,1)

      call genX3(nrens,nrobs,nrmin,eig,Z,H,X3)

      call dgemm('t','n',nrens,nrens,nrobs,1.0,S,nrobs,X3,nrobs,0.0,X5,nrens)
      deallocate(Z,X3,eig)
   else
      print '(a,i3)','invalid mode_analysis=',mode_analysis
      error stop
   endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   W = W - steplength*(W - X5)
!   W = (1.0-steplength)*W + steplength*X5

end subroutine

function proj(X,n,nrens)
   implicit none
   integer, intent(in) :: n
   integer, intent(in) :: nrens
   real proj(n,nrens)
   real, intent(in) :: X(n,nrens)

   integer i
   real mean

   do i=1,n
      mean=sum(X(i,1:nrens))/real(nrens)
      proj(i,:)=X(i,:)-mean
   enddo
   proj=proj/sqrt(real(nrens-1))

end function

end module
