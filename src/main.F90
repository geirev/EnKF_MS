program main
   use mod_dimensions, only: nx
   use mod_state
   use mod_observation, only: observation
   use m_readinfile
   use m_set_random_seed2, only: set_random_seed2
   use m_model, only: model,model_init,model_finalize
   use m_pseudo1D, only: pseudo1D,pseudo1D_finalize
   use m_fixsample1D, only: fixsample1D
   use m_obsxloc, only: obsxloc
   use m_obstloc, only: obstloc
   use m_obscount, only: obscount
   use m_obspoints, only: obspoints
   use m_assimilation_old, only: assimilation_old
   use m_assimilation_window, only: assimilation_window,resimulate
   use m_prepD, only: prepD
   use m_windowstat, only: windowstat
   use m_covstat, only: covstat
   use m_gnuplot, only: gnuplot
   implicit none

   type(state), allocatable :: win(:,:)    ! The ensemble of realizations over an assimilation window.
   type(state), allocatable :: win0(:,:)   ! Initial ensemble of realizations over an assimilation window.
   type(state), allocatable :: mem(:)      ! The ensemble of realizations
   type(state) ref                         ! reference solution
   type(state) ave                         ! ensemble average

   real, allocatable :: samples(:,:)       ! work array used when sampling in pseudo1D

! Spacew time statistics diagnostic variables
   type(state), allocatable :: refout(:)   ! ensemble average as a function of space and time
   type(state), allocatable :: mean(:)     ! ensemble average as a function of space and time
   type(state), allocatable :: stdt(:)     ! ensemble std dev as a function of space and time
   type(state), allocatable :: rest(:)     ! ensemble std dev as a function of space and time
   type(state), allocatable :: covo(:)     ! ensemble std dev as a function of space and time
   type(state), allocatable :: cova(:)     ! ensemble std dev as a function of space and time
   type(substate), allocatable :: rmse(:)  ! time series of rmse values (mean - referece)
   type(substate), allocatable :: rmss(:)  ! time series of rms std.dev values
   type(substate) rmset(1)                  ! Total rmse value (mean - referece)
   type(substate) rmsst(1)                  ! Total rmss value rms of std.dev.

! Observation location variables
   integer, allocatable :: obsoloc(:)      ! location of ocean observations in space
   integer, allocatable :: obsaloc(:)      ! location of atmos observations in space
   integer, allocatable :: obsotimes(:)    ! location of ocean observations in time
   integer, allocatable :: obsatimes(:)    ! location of atmos observations in time

   type(observation), allocatable :: obs(:)! Stores all observation information in a DA window

! Unperturbed observations, repeated across ensemble members.
   real, allocatable :: DA(:,:)

! other variables
   integer tini                            ! start time of an assimilation window
   integer tfin                            ! end   time of an assimilation window
   integer nrobs                           ! Total number of measurement per assimilation window

   integer j,k,l,iter,ios
   logical existing
   real :: dxsamp=1.0
   real, allocatable :: costf(:,:)

   call readinfile()

   call set_random_seed2

   call model_init()

! Now that we know all dimensions, allocate the main arrays
   allocate (win(0:nrt,nrens))
   if (.not.oldana) allocate (win0(0:min(nrw,nrt),nrens))
   allocate (refout(0:nrt))
   allocate (mean(0:nrt))
   allocate (stdt(0:nrt))
   allocate (mem(nrens))
   allocate (samples(nx,nrens))
   allocate (rmse(0:nrt))
   allocate (rmss(0:nrt))

   allocate (obsoloc(nro))
   allocate (obsaloc(nra))
   allocate (obsotimes(nrt))
   allocate (obsatimes(nrt))

   allocate(costf(nmda,nrwindows))
   costf=0.0

!   call omp_set_num_threads(10)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Uniformly distributed measurements for ocean and atmosphere in space and time
   print *,'Ocean observation locations'
   call obsxloc(nro,obsoloc)
   call obstloc(nrt,obst0o,obsdto,obsotimes)
   call obspoints(trim(outdir)//'/obsloco',obsotimes,nrt,obsoloc,nro)

   print *,'Atmos observation locations'
   call obsxloc(nra,obsaloc)
   call obstloc(nrt,obst0a,obsdta,obsatimes)
   call obspoints(trim(outdir)//'/obsloca',obsatimes,nrt,obsaloc,nra)


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! The true solution smooth pseudo random field drawn from  N(0,1,rh).
   call pseudo1D(ref%ocean,nx,1,rh%ocean,dxsamp,nx)
   call pseudo1D(ref%atmos,nx,1,rh%atmos,dxsamp,nx)
   print *,'main: ref ok'

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! First guess solution stored in ave
   call pseudo1D(ave%ocean,nx,1,rh%ocean,dxsamp,nx)
   call pseudo1D(ave%atmos,nx,1,rh%atmos,dxsamp,nx)
   ave=(ave + ref)*(1.0/sqrt(2.0))
   print *,'main: fg ok'

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Initialization of ensemble
   call pseudo1D(samples,nx,nrens,rh%ocean,dxsamp,nx)
   if (samp_fix) call fixsample1D(samples,nx,nrens)
   do j=1,nrens
      mem(j)%ocean(1:nx)=samples(1:nx,j)
   enddo

   call pseudo1D(samples,nx,nrens,rh%atmos,dxsamp,nx)
   if (samp_fix) call fixsample1D(samples,nx,nrens)
   do j=1,nrens
      mem(j)%atmos(1:nx)=samples(1:nx,j)
   enddo

   do j=1,nrens
      mem(j)%ocean=ave%ocean + sqrt(inivar%ocean)*mem(j)%ocean
      mem(j)%atmos=ave%atmos + sqrt(inivar%atmos)*mem(j)%atmos
   enddo
   print *,'main: ensemble ok'


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Loop over assimilation windows
   print '(a)','---------------------------------------------------------------------------'
   tfin=0
   do l=1,nrwindows                                   ! Integrate model over the assimilation window
      tini=tfin                                  ! time at beginning of assimilation window
      if (l==1 .and. nspin_da>0) then
         tfin=nspin_da
      else
         tfin=tfin+min(nrw,nrt-tfin)                                      ! time at end of assimilation window
      endif
      print *
      print '(a)','---------------------------------------------------------------------------'
      print '(a,i3.3,a,i5.5,a,i5.5)','DA window number ',l,' running from ',tini,' to ',tfin
      print *

! Reference solution over assimilation window stored in refout
      refout(tini)=ref
      do k=tini+1,tfin
         call model(ref)
         refout(k)=ref
      enddo

      print '(tr5,a,i3,a,f10.2,a,i3)','main: prior ensemble simulation:  window=',l
      win(tini,:)=mem
      call resimulate(win,tini,tfin)


! Counting the number of measurements in the current DA window
      nrobs=obscount(nrt,tini,tfin,obsotimes,obsatimes,nro,nra)
      print '(tr5,a,i5)','main: Total number of measurements in the DA window= ',nrobs
      print *

      if ((nrobs > 0).and.(tini >= nspin_da)) then
         allocate(obs(nrobs),DA(nrobs,nrens))
         call prepD(obs,DA,refout,nrobs,tini,tfin,obsoloc,obsaloc,obsotimes,obsatimes)
         if (oldana) then
            do iter=1,nmda
               call assimilation_old(obs,win,DA,tini,tfin,nrobs,iter)
               if (iter<nmda .or. lsim) call resimulate(win,tini,tfin)
            enddo
         else
            win0(0:tfin-tini,:)=win(tini:tfin,:)
            call assimilation_window(obs,win,win0,DA,tini,tfin,costf(:,l))
         endif
         deallocate(obs,DA)
      endif

! Continue integration in next assimilation window from final value of current window
      mem(:)=win(tfin,:)

   enddo ! End loop over assimilation windows





! Compute ensemble mean and variance over current DA window
   call windowstat(win,nrt,nrens,mean,stdt)

! Compute root-mean-squared errors and std. dev.
   rmset(1)=0.0
   rmsst(1)=0.0
   do k=0,nrt
      rmse(k)=sqrt(average((mean(k)-refout(k))*(mean(k)-refout(k))))
      rmss(k)=sqrt(average(stdt(k)*stdt(k)))
      if (k > nspin_stat) rmset(1)=rmset(1)+rmse(k)*rmse(k)
      if (k > nspin_stat) rmsst(1)=rmsst(1)+rmss(k)*rmss(k)
   enddo
   open(10,file=trim(outdir)//'/rmse.dat',status='replace')
      do k=0,nrt
         write(10,'(i5,1024g12.4)')k,rmse(k)%Atmos,rmse(k)%Ocean,rmss(k)%Atmos,rmss(k)%Ocean
      enddo
   close(10)
   if (nrt>nspin_stat) then
      rmset(1)=sqrt(rmset(1)/real(nrt-nspin_stat))
      rmsst(1)=sqrt(rmsst(1)/real(nrt-nspin_stat))
      open(10,file=trim(outdir)//'/rmset.dat',status='replace')
      write(10,'(10g12.4)')rmset%Atmos,rmset%Ocean,rmsst%Atmos,rmsst%Ocean
      close(10)
   else
      print '(a)','No diagnostic steps after nspin_stat; rmset.dat omitted.'
      inquire(file=trim(outdir)//'/rmset.dat',exist=existing)
      if (existing) then
         open(10,file=trim(outdir)//'/rmset.dat',status='old',iostat=ios)
         if (ios==0) close(10,status='delete')
      endif
   endif

! Print the cost functions values for each window.
   if (cmethod == 'IES') then
      open(10,file=trim(outdir)//'/costf.dat',status='replace')
         do iter=1,nmda
            write(10,'(i5,1000g12.4)')iter,costf(iter,1:nrwindows)
         enddo
      close(10)
   endif

! Dumping reference solution, mean and standard deviations for plotting
   if (lglobstat) then
   allocate(rest(0:nrt),covo(0:nrt),cova(0:nrt))
   call gnuplot('gnu_ref',refout,nrt,outdir)
   call gnuplot('gnu_ave',mean,nrt,outdir)
   call gnuplot('gnu_std',stdt,nrt,outdir)
   do k=0,nrt
      rest(k)=mean(k)-refout(k)
      rest(k)=abs(rest(k))
   enddo
   call gnuplot('gnu_res',rest,nrt,outdir)
      call covstat(win,nrt,nrens,mean,stdt,covo,cova,outdir)
      call gnuplot('gnu_covo',covo,nrt,outdir)
      call gnuplot('gnu_cova',cova,nrt,outdir)
   endif

   call model_finalize()
   call pseudo1D_finalize()
end program main

