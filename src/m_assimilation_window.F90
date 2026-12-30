module m_assimilation_window
   implicit none
   private
   public :: assimilation_window,resimulate
contains
! EnKF_MS-specific driver: the common coefficient update, whitening,
! objective and trial acceptance are supplied by EnKF_analysis.
! Keep the window/resimulation policy and perturbation draws unchanged.
subroutine assimilation_window(obs,win,win0,DA,tini,tfin,cost)
   use mod_state, only: state
   use mod_observation, only: observation
   use m_readinfile, only: nrt,nrens,nmda,cmethod,steplength0,mode_analysis,truncation,lsim,covmodel
   use m_pertE, only: pertE,observation_covariance
   use m_prepY, only: prepY
   use m_scaling, only: covariance_factor,whiten
   use m_ies, only: ies
   use m_costfunction, only: costfunction
   use m_ies_steplength, only: accept_trial
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   type(observation), intent(in) :: obs(:)
   type(state), intent(inout) :: win(0:nrt,nrens),win0(0:,:)
   real, intent(in) :: DA(size(obs),nrens)
   integer, intent(in) :: tini,tfin
   real, intent(out) :: cost(nmda)
   real, allocatable :: D(:,:),E(:,:),Y(:,:),Ytrial(:,:),W(:,:),Wtrial(:,:),L(:,:),sigma(:)
   real steplength,accepted_cost,trial_cost,factor
   integer iter,nobs
   logical last_rejected

   nobs=size(obs)
   allocate(D(nobs,nrens),E(nobs,nrens),Y(nobs,nrens),Ytrial(nobs,nrens))
   allocate(W(nrens,nrens),Wtrial(nrens,nrens),sigma(nobs))
   sigma=sqrt(obs%var)
   if (trim(covmodel)=='gaussian') then
      allocate(L(nobs,nobs))
      call observation_covariance(obs,L)
      call covariance_factor(L)
   endif
   W=0.0
   cost=0.0
   if (cmethod=='MDA') then
      ! Use alpha=nmda at every step. Normalize both measurements and predictions by sqrt(alpha R).
      factor=sqrt(real(nmda))
      do iter=1,nmda
         call pertE(E,obs,.true.)
         D=DA+factor*E
         call whiten(D,sigma=sigma,L=L)
         D=D/factor
         call prepY(Y,win,obs)
         call whiten(Y,sigma=sigma,L=L)
         Y=Y/factor
         W=0.0
         call ies(Y,D,W,nrens,nobs,1.0,mode_analysis,truncation)
         if (iter==nmda .and. .not.lsim) then
            call transform_window(win,win0,W,tini,tfin)
         else
            call transform_window(win,win0,W,tini,tini)
            call resimulate(win,tini,tfin)
         endif
         if (iter<nmda) win0(0:tfin-tini,:)=win(tini:tfin,:)
      enddo
   else
      ! Fixed perturbations and fixed whitening for the entire IES window.
      call pertE(E,obs,.true.)
      D=DA+E
      call whiten(D,sigma=sigma,L=L)
      call prepY(Y,win,obs)
      call whiten(Y,sigma=sigma,L=L)
      accepted_cost=costfunction(W,D-Y,nrens,nobs)
      if (.not.ieee_is_finite(accepted_cost)) error stop 'IES: nonfinite prior cost'
      steplength=steplength0
      last_rejected=.false.
      do iter=1,nmda
         Wtrial=W
         call ies(Y,D,Wtrial,nrens,nobs,steplength,mode_analysis,truncation)
         call transform_window(win,win0,Wtrial,tini,tini)
         call resimulate(win,tini,tfin)
         call prepY(Ytrial,win,obs)
         call whiten(Ytrial,sigma=sigma,L=L)
         trial_cost=costfunction(Wtrial,D-Ytrial,nrens,nobs)
         last_rejected=.not.accept_trial(trial_cost,accepted_cost,steplength,verbose=.true.)
         if (.not.last_rejected) then
            W=Wtrial
            Y=Ytrial
            accepted_cost=trial_cost
         endif
         cost(iter)=accepted_cost
         print '(a,i4,a,g15.7)','IES: trial ',iter,', accepted cost=',accepted_cost
         if (steplength<0.01) then
            cost(iter:nmda)=accepted_cost
            exit
         endif
      enddo
      ! The optional regression update uses the *accepted* W, never a rejected trial.
      if (.not.lsim) then
         call transform_window(win,win0,W,tini,tfin)
      elseif (last_rejected) then
         call transform_window(win,win0,W,tini,tini)
         call resimulate(win,tini,tfin)
      endif
   endif
end subroutine

! Pack state explicitly; no assumptions about the storage layout of type(state).
subroutine transform_window(win,prior,W,tini,tfin)
   use mod_dimensions, only: nx,ndim
   use m_ies, only: ensemble_transform
   use mod_state, only: state
   use m_readinfile, only: nrt,nrens
   type(state), intent(inout) :: win(0:nrt,nrens)
   type(state), intent(in) :: prior(0:,:)
   real, intent(in) :: W(nrens,nrens)
   integer, intent(in) :: tini,tfin
   real, allocatable :: A(:,:),B(:,:),X(:,:)
   integer k,j
   allocate(A(ndim,nrens),B(ndim,nrens),X(nrens,nrens))
   call ensemble_transform(W,X,nrens)
   ! Retain the original full-state DGEMM, avoiding a change in blocking
   ! or the order of floating-point operations during the migration.
   do k=tini,tfin
      do j=1,nrens
         A(1:nx,j)=prior(k-tini,j)%atmos
         A(nx+1:ndim,j)=prior(k-tini,j)%ocean
      enddo
      call dgemm('N','N',ndim,nrens,nrens,1.0,A,ndim,X,nrens,0.0,B,ndim)
      do j=1,nrens
         win(k,j)%atmos=B(1:nx,j)
         win(k,j)%ocean=B(nx+1:ndim,j)
      enddo
   enddo
end subroutine

subroutine resimulate(win,tini,tfin)
   use mod_state, only: state
   use m_model, only: model
   use m_readinfile, only: nrt,nrens
   type(state), intent(inout) :: win(0:nrt,nrens)
   integer, intent(in) :: tini,tfin
   type(state) member
   integer j,k
!$omp parallel do private(member,k)
   do j=1,nrens
      member=win(tini,j)
      do k=tini+1,tfin
         call model(member)
         win(k,j)=member
      enddo
   enddo
!$omp end parallel do
end subroutine
end module
