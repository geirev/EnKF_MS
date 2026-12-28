module m_assimilation_old
   implicit none
   private
   public :: assimilation_old
contains
subroutine assimilation_old(obs,win,DA,tini,tfin,nrobs,iter)
   use mod_dimensions, only: nx,ndim
   use mod_state, only: state
   use mod_observation, only: observation
   use m_readinfile, only: nrt,nrens,local,mode_analysis,truncation,obs_radius,obs_truncation,&
                         lcovsmooth,obsdamping,lrandrot,lupdate_randrot,lsymsqrt,inflate,infmult
   use m_enkfprep, only: enkfprep
   use m_analysis, only: analysis
   use m_scaling, only: covariance_factor,whiten
   integer, intent(in) :: nrobs,tini,tfin,iter
   type(observation), intent(in) :: obs(nrobs)
   type(state), intent(inout) :: win(0:nrt,nrens)
   real, intent(in) :: DA(nrobs,nrens)
   real, allocatable :: S(:,:),E(:,:),D(:,:),R(:,:),innov(:)
   real, allocatable :: subS(:,:),subE(:,:),subD(:,:),subR(:,:),subinnov(:),subwin(:,:)
   real, allocatable :: L(:,:)
   integer, allocatable :: idx(:)
   logical :: active(nrobs)
   real :: dist(nrobs),corrA,corrO,anA(nrens),anO(nrens),anS(nrens),stdA,stdO,stdS
   real :: truncdist,beta,lcovb,Einfl
   integer i,j,k,m,n,nt,idist
   allocate(S(nrobs,nrens),E(nrobs,nrens),D(nrobs,nrens),R(nrobs,nrobs),innov(nrobs))
   call enkfprep(obs,S,E,D,DA,R,innov,win)
   nt=tfin-tini+1
   print '(a,i4,a,i3)','assimilation_old: iter=',iter,', mode=',mode_analysis
   if (local==0) then
      allocate(subwin(ndim*nt,nrens))
      do j=1,nrens
         do k=tini,tfin
            m=ndim*(k-tini)
            subwin(m+1:m+nx,j)=win(k,j)%atmos
            subwin(m+nx+1:m+ndim,j)=win(k,j)%ocean
         enddo
      enddo
      if (mode_analysis==10) then
         allocate(L(nrobs,nrobs))
         L=R
         call covariance_factor(L)
         call whiten(S,innov,L)
         call whiten(D,innov,L)
      endif
      call analysis(subwin,R,E,S,D,innov,ndim*nt,nrens,nrobs,.true.,truncation,mode_analysis,&
                    lrandrot,lupdate_randrot,lsymsqrt,inflate,infmult,1)
      do j=1,nrens
         do k=tini,tfin
            m=ndim*(k-tini)
            win(k,j)%atmos=subwin(m+1:m+nx,j)
            win(k,j)%ocean=subwin(m+nx+1:m+ndim,j)
         enddo
      enddo
      return
   endif

   ! Selection uses end-of-window correlations, consistently with the original method.
   select case(local)
   case(1)
      truncdist=obs_radius
   case(2)
      truncdist=1.0-obs_truncation
   case default
      error stop 'assimilation_old: invalid localization mode'
   end select
   beta=0.5
   lcovb=1.0
   if (lcovsmooth .and. obsdamping>1.0) lcovb=(1.0-beta)*truncdist/sqrt(log(obsdamping))

   do i=1,nx
      if (local==1) then
         do m=1,nrobs
            idist=abs(obs(m)%xloc-i)
            dist(m)=real(min(idist,nx-idist))
         enddo
      else
         anA=win(tfin,:)%atmos(i)
         anO=win(tfin,:)%ocean(i)
         anA=anA-sum(anA)/real(nrens)
         anO=anO-sum(anO)/real(nrens)
         stdA=norm2(anA)
         stdO=norm2(anO)
         do m=1,nrobs
            anS=S(m,:)
            stdS=norm2(anS)
            corrA=0.0
            corrO=0.0
            if (stdS>0.0) then
               if (stdA>0.0) corrA=dot_product(anS/stdS,anA/stdA)
               if (stdO>0.0) corrO=dot_product(anS/stdS,anO/stdO)
            endif
            dist(m)=1.0-min(1.0,max(abs(corrA),abs(corrO)))
         enddo
      endif
      active=dist<truncdist
      n=count(active)
      if (n==0) cycle
      idx=pack([(m,m=1,nrobs)],active)
      subD=D(idx,:)
      subE=E(idx,:)
      subS=S(idx,:)
      subinnov=innov(idx)
      subR=R(idx,idx)
      if (lcovsmooth .and. obsdamping>1.0) then
         do m=1,n
            if (dist(idx(m))<=beta*truncdist) cycle
            Einfl=exp(((dist(idx(m))-beta*truncdist)/lcovb)**2)
            subD(m,:)=subD(m,:)+(Einfl-1.0)*subE(m,:)
            subE(m,:)=Einfl*subE(m,:)
            subR(m,:)=Einfl*subR(m,:)
            subR(:,m)=Einfl*subR(:,m)
         enddo
      endif
      if (mode_analysis==10) then
         L=subR
         call covariance_factor(L)
         call whiten(subS,subinnov,L)
         call whiten(subD,subinnov,L)
         deallocate(L)
      endif
      allocate(subwin(2*nt,nrens))
      do j=1,nrens
         do k=tini,tfin
            m=2*(k-tini)
            subwin(m+1,j)=win(k,j)%atmos(i)
            subwin(m+2,j)=win(k,j)%ocean(i)
         enddo
      enddo
      call analysis(subwin,subR,subE,subS,subD,subinnov,2*nt,nrens,n,.false.,truncation,mode_analysis,&
                    lrandrot,lupdate_randrot,lsymsqrt,inflate,infmult,1)
      do j=1,nrens
         do k=tini,tfin
            m=2*(k-tini)
            win(k,j)%atmos(i)=subwin(m+1,j)
            win(k,j)%ocean(i)=subwin(m+2,j)
         enddo
      enddo
      deallocate(subwin,idx,subD,subE,subS,subR,subinnov)
   enddo
end subroutine
end module
