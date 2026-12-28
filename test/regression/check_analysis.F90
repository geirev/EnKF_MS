program check_analysis
   use mod_dimensions, only: nx
   use mod_state, only: state,assignment(=)
   use mod_observation, only: observation
   use m_readinfile, only: covmodel,rd,dx,nrt,nrens,nmda,cmethod,local,mode_analysis,truncation,&
       obs_radius,lcovsmooth,obsdamping,Rexact,lrandrot,lupdate_randrot,lsymsqrt,inflate,infmult
   use m_ies, only: ies
   use m_ies_steplength, only: accept_trial
   use m_pertE, only: pertE,observation_covariance
   use m_scaling, only: covariance_factor,whiten
   use m_assimilation_old, only: assimilation_old
   use m_model, only: alpha,omega,eps,lxa,lxo,modpar,ldiff_nyquist,model_init,model,model_finalize
   implicit none
   integer, parameter :: N=4
   real :: Y(1,N),D(1,N),W(N,N),expected(N,N),S(N),X(N,N),Y2(1,N),H(N),e(N),step
   real :: sigma(4),R(4,4),sample(4,4)
   real, allocatable :: errors(:,:),L(:,:)
   type(observation) obs(4),one(1)
   type(state) win(0:1,N)
   real :: DA(1,N),before(N),wave(nx),diff,amp
   type(state) member
   integer i,j,nseed,unit
   integer, allocatable :: seed(:)
   call random_seed(size=nseed)
   allocate(seed(nseed))
   seed=12345
   call random_seed(put=seed)
   open(newunit=unit,file='seed.dat',status='replace')
   write(unit,*)seed
   close(unit)

   Y(1,:)=[-2.0,-1.0,1.0,2.0]
   D(1,:)=[1.0,3.0,2.0,4.0]
   S=(Y(1,:)-sum(Y)/N)/sqrt(real(N-1))
   H=D(1,:)-Y(1,:)
   do j=1,N
      expected(:,j)=S*H(j)/(1.0+dot_product(S,S))
   enddo
   W=0.0
   call ies(Y,D,W,N,1,1.0,10,1.0)
   call check(maxval(abs(W-expected))<1.e-12,'mode 10 linear update')
   X=W/sqrt(real(N-1))
   do i=1,N
      X(i,i)=X(i,i)+1.0
   enddo
   Y2=matmul(Y,X)
   call ies(Y2,D,W,N,1,1.0,10,1.0)
   call check(maxval(abs(W-expected))<1.e-10,'mode 10 second linear iteration')

   e=D(1,:)-sum(D)/N
   do j=1,N
      expected(:,j)=S*H(j)/(dot_product(S,S)+dot_product(e,e)/real(N-1))
   enddo
   W=0.0
   call ies(Y,D,W,N,1,1.0,13,1.0)
   call check(maxval(abs(W-expected))<1.e-12,'mode 13 single observation')
   Y=1.0
   W=0.0
   call ies(Y,D,W,N,1,1.0,10,1.0)
   call check(maxval(abs(W))<1.e-12,'zero sensitivity')
   call ies(Y,D,W,N,1,1.0,13,1.0)
   call check(maxval(abs(W))<1.e-12,'zero sensitivity low rank')
   step=1.0
   call check(.not.accept_trial(2.0,1.0,step),'reject cost increase')
   call check(abs(step-0.5)<1.e-12,'halve step on rejection')
   call check(accept_trial(0.5,1.0,step),'accept cost decrease')

   covmodel='gaussian'
   dx=1.0
   rd=10.0
   obs(1)=observation(0.0,1.0,1,1,'ocean')
   obs(2)=observation(0.0,2.0,nx,1,'ocean')
   obs(3)=observation(0.0,1.0,1,2,'ocean')
   obs(4)=observation(0.0,1.0,1,1,'atmos')
   allocate(errors(4,2500))
   call pertE(errors,obs,.true.)
   call observation_covariance(obs,R)
   sample=matmul(errors,transpose(errors))/real(size(errors,2)-1)
   call check(maxval(abs(sample-R))<0.15,'sampled periodic observation covariance')
   sigma=sqrt(obs%var)
   L=R
   call covariance_factor(L)
   call whiten(errors,sigma,L)
   sample=matmul(errors,transpose(errors))/real(size(errors,2)-1)
   do i=1,4
      sample(i,i)=sample(i,i)-1.0
   enddo
   call check(maxval(abs(sample))<0.15,'correlated observations whitened')

   ! A measurement at x=1 must affect x=nx, not x=100.
   covmodel='diagonal'
   nrt=1
   nrens=N
   nmda=1
   cmethod='MDA'
   local=1
   mode_analysis=10
   truncation=1.0
   obs_radius=2.0
   lcovsmooth=.false.
   obsdamping=1.0
   Rexact=.true.
   lrandrot=.false.
   lupdate_randrot=.false.
   lsymsqrt=.true.
   inflate=0
   infmult=1.0
   one(1)=observation(5.0,1.0,1,1,'ocean')
   DA=5.0
   do j=1,N
      win(0,j)=real(j)
      win(1,j)=real(j)
      before(j)=real(j)
   enddo
   call assimilation_old(one,win,DA,0,1,1,1)
   call check(maxval(abs(win(1,:)%ocean(nx)-before))>1.e-6,'periodic local observation influences boundary')
   call check(maxval(abs(win(1,:)%ocean(100)-before))<1.e-12,'remote observation excluded')
   ! Verify the optional even-derivative Nyquist correction independently.
   alpha=modpar(0.0,-0.01,0.0,0.0,0.0)
   omega=modpar(0.0,0.0,0.0,0.0,0.0)
   eps=1.0
   lxa=real(nx)
   lxo=real(nx)
   do i=1,nx
      wave(i)=(-1.0)**i
   enddo
   member=0.0
   member%atmos=wave
   ldiff_nyquist=.false.
   call model_init()
   call model(member)
   call check(maxval(abs(member%atmos-wave))<1.e-10,'legacy Nyquist mode')
   call model_finalize()
   member%atmos=wave
   ldiff_nyquist=.true.
   call model_init()
   call model(member)
   diff=alpha%d2*acos(-1.0)**4
   amp=((1.0+diff/32.0)/(1.0-diff/32.0))**16
   call check(maxval(abs(member%atmos-amp*wave))<1.e-10,'corrected Nyquist diffusion')
   call model_finalize()
   print '(a)','Analysis and spectral model regression tests passed.'
contains
   subroutine check(ok,label)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: label
      if (.not.ok) then
         print '(a)','FAIL: '//label
         error stop 1
      endif
   end subroutine
end program
