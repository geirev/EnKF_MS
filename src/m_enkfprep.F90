module m_enkfprep
   implicit none
contains
subroutine enkfprep(obs,S,E,D,DA,R,innov,win)
   use mod_state, only: state
   use mod_observation, only: observation
   use m_readinfile, only: nrens,nmda,cmethod,Rexact,mode_analysis
   use m_prepY, only: prepY
   use m_pertE, only: pertE,observation_covariance
   use m_scaling, only: normalize_rows
   type(observation), intent(in) :: obs(:)
   type(state), intent(in) :: win(0:,:)
   real, intent(in) :: DA(:,:)
   real, intent(out) :: S(:,:),E(:,:),D(:,:),R(:,:),innov(:)
   real :: Y(size(obs),nrens),meanY(size(obs)),factor
   integer j
   call prepY(Y,win,obs)
   call pertE(E,obs,.true.)
   factor=1.0
   if (cmethod=='MDA') factor=real(nmda)
   E=sqrt(factor)*E
   if (Rexact .or. mode_analysis==10) then
      call observation_covariance(obs,R)
      R=factor*R
   else
      R=matmul(E,transpose(E))/real(nrens-1)
   endif
   meanY=sum(Y,dim=2)/real(nrens)
   do j=1,nrens
      S(:,j)=Y(:,j)-meanY
   enddo
   D=DA+E-Y
   innov=obs%d-meanY
   call normalize_rows(R,S,E,D,innov)
end subroutine
end module
