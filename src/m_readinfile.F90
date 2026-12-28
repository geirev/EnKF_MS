module m_readinfile
! Variables read from infile
   use mod_state
   use m_model
   implicit none

   integer nrt                           ! Number of timesteps
   integer nrw                           ! Number of timesteps within a data assimilation window
   integer nspin_da,nspin_stat           ! assimilation and diagnostic spin-up steps
   integer nrwindows                     ! Number of data assimilation windows


   type(substate) inivar
   type(substate) sysvar
   type(substate) obsvar

   integer obst0o                        ! time of first ocean observations
   integer obst0a                        ! time of first atmos observations
   integer obsdto                        ! time between ocean observations
   integer obsdta                        ! time between atmos observations
   integer nro                           ! Number of ocean measurement per assimilation time
   integer nra                           ! Number of atmos measurement per assimilation time

   integer nrens                         ! ensemble size
   integer nmda                          ! Number of mda steps (1=ES)
   real    steplength0                    ! IES steplength
   character(len=3) cmethod              ! MDA or IES
   integer mode_analysis                 ! 1 standard, 2 fixed R
   logical samp_fix
   logical :: lupdate_randrot=.true.
   logical :: lrandrot=.true.            ! random rotation in SQRT schemes
   logical :: lsymsqrt=.true.             ! Symetrical square root in SQRT schemes

! inflation
   integer inflate                       ! 0--no inflation, 1--constant inflation, 2--adaptive inflation
   real infmult                          ! constant inflation or adjustment of adaptive inflation

! local analysis
   integer local                         ! 0-no localization, 1-distance based, 2-adaptive
   real obs_radius                       ! Number of grid cells for including measurements (distance based)
   real obs_truncation                   ! Correlations for truncating measurements in adaptive scheme
   real, parameter :: default_trunc_std=3.0    ! Default adaptive localization truncation at 3 std devs
   real trunc_std                        ! Adaptive localization truncation at trunc_std std devs
   logical lcovsmooth                    ! Additional damping of furthest local measurements
   real obsdamping                       ! Max inflation for furthest measurements

! parameters for analysis scheme
   real truncation                       ! Truncation of singular values
   character(len=8) covmodel             ! Diagonal or Gaussian measurement error covariance model
   real rd                               ! Horizontal correlation of observation errors in Gaussian case
   logical Rexact                        ! Use exact(true) or lowrank(false) R matrix
   real dx

   integer nsh

! Diagnostics
   logical lglobstat                     ! Dump global statistics output
   character(len=25) outdir
   logical oldana

   logical :: lm                         ! Levenberg-Marquardt in IES algorithm
   logical :: lsim                       ! Ensemble simulation over window in final MDA or IES step

contains
subroutine readinfile
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use mod_dimensions, only: nx
   implicit none
   integer unit,ios,lineno,exitcode,i
   character(len=512) line,msg
   character(len=3) ver
   character(len=512) directory
   character(len=*), parameter :: allowed='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.-'

   lineno=0
   open(newunit=unit,file='infile.in',status='old',action='read',iostat=ios,iomsg=msg)
   if (ios/=0) then
      print '(a)','Unable to open infile.in: '//trim(msg)
      error stop 1
   endif
   call next_line('version')
   if (line(1:1)/='#') error stop 'infile.in: expected #1.1 version header'
   ver=line(2:4)
   if (ver/='1.0' .and. ver/='1.1') error stop 'infile.in: unsupported version; use test example'
   call get_string(directory,'outdir')
   if (len_trim(directory)>len(outdir) .or. len_trim(directory)==0) error stop 'invalid output directory length'
   if (verify(trim(directory),allowed)/=0 .or. directory=='.' .or. directory=='..' .or. directory(1:1)=='-') &
      error stop 'outdir must be a simple directory name (letters, digits, _, . or -)'
   outdir=trim(directory)
   call get_int(nrens,'nrens')
   call get_int(nrt,'nrt')
   call get_int(nrw,'nrw')
   nspin_da=50
   nspin_stat=200
   if (ver=='1.1') then
      call next_line('nspin_da, nspin_stat')
      read(line,*,iostat=ios,iomsg=msg)nspin_da,nspin_stat
      call checked('nspin_da, nspin_stat')
   endif
   if (nrens<2 .or. nrt<1 .or. nrw<1) error stop 'require nrens>=2, nrt>=1, nrw>=1'
   if (nspin_da<0 .or. nspin_da>nrt .or. nspin_stat<0) error stop 'invalid spin-up periods'
   nrwindows=(nrt-nspin_da)/nrw
   if (mod(nrt-nspin_da,nrw)/=0) nrwindows=nrwindows+1
   if (nspin_da>0) nrwindows=nrwindows+1
   print '(a,i0)','nrwindows= ',nrwindows
   call get_logical(lglobstat,'lglobstat')

   call section('#1')
   call get_real(rh%ocean,'rh%ocean')
   call get_real(rh%atmos,'rh%atmos')
   call get_int(nsh,'nshapiro')
   if (min(rh%ocean,rh%atmos)<=0.0) error stop 'initial correlation lengths must be positive'
   if (nsh/=0) error stop 'Shapiro filtering is not implemented: set nsh=0'

   call section('#2')
   call get_logical(samp_fix,'samp_fix')
   call get_std(inivar%ocean,'inistd%ocean')
   call get_std(inivar%atmos,'inistd%atmos')
   call get_std(sysvar%ocean,'sysstd%ocean')
   call get_std(sysvar%atmos,'sysstd%atmos')
   call get_std(obsvar%ocean,'obsstd%ocean')
   call get_std(obsvar%atmos,'obsstd%atmos')
   if (max(sysvar%ocean,sysvar%atmos)>0.0) error stop 'system noise is not implemented: use zero'

   call section('#3')
   call get_int(nro,'nro')
   call get_int(nra,'nra')
   call get_int(obst0o,'obst0o')
   call get_int(obst0a,'obst0a')
   call get_int(obsdto,'obsdto')
   call get_int(obsdta,'obsdta')
   if (min(nro,nra)<0 .or. max(nro,nra)>nx) error stop 'observation counts must be in [0,nx]'
   if (min(obst0o,obst0a)<1 .or. min(obsdto,obsdta)<1) error stop 'observation times and intervals must be positive'
   if (nro>0 .and. obsvar%ocean<=0.0) error stop 'ocean observation variance must be positive'
   if (nra>0 .and. obsvar%atmos<=0.0) error stop 'atmospheric observation variance must be positive'

   call section('#4')
   call get_logical(oldana,'oldana')
   call get_string(cmethod,'cmethod')
   call get_int(nmda,'nmda')
   call get_real(steplength0,'steplength0')
   call get_int(mode_analysis,'mode_analysis')
   call get_logical(lm,'lm')
   call get_logical(lsim,'lsim')
   call get_real(truncation,'truncation')
   call get_string(covmodel,'covmodel')
   call get_real(rd,'rd')
   call get_logical(Rexact,'Rexact')
   call get_logical(lrandrot,'lrandrot')
   call next_line('inflate, infmult')
   read(line,*,iostat=ios,iomsg=msg)inflate,infmult
   call checked('inflate, infmult')
   if (.not.ieee_is_finite(infmult)) error stop 'invalid inflation multiplier'

   if (cmethod/='MDA' .and. cmethod/='IES') error stop 'cmethod must be MDA or IES'
   if (nmda<1) error stop 'nmda must be positive'
   if (steplength0<=0.0 .or. steplength0>1.0) error stop 'steplength must be in (0,1]'
   if (lm) error stop 'Levenberg-Marquardt is not implemented'
   if (truncation<=0.0 .or. truncation>1.0) error stop 'invalid SVD truncation'
   if (covmodel/='diagonal' .and. covmodel/='gaussian') error stop 'invalid observation covariance model'
   if (covmodel=='gaussian' .and. rd<=0.0) error stop 'Gaussian correlation length must be positive'
   if (inflate<0 .or. inflate>3 .or. infmult<0.0) error stop 'invalid inflation settings'
   if (oldana) then
      if (cmethod/='MDA') error stop 'old analysis only supports ES/ES-MDA'
      select case(mode_analysis)
      case(10,11,12,13,21,22,23)
      case default
         error stop 'unsupported old analysis mode'
      end select
      if ((mode_analysis==11 .or. mode_analysis==12 .or. mode_analysis==21 .or. mode_analysis==22) &
          .and. .not.Rexact) print '(a)','Warning: using sample R; it may be rank deficient.'
   else
      if (mode_analysis/=10 .and. mode_analysis/=13) error stop 'new analysis supports modes 10 and 13'
      if (inflate/=0) error stop 'inflation is not implemented for the new analysis'
      if (Rexact) print '(a)','Note: Rexact applies to the old analysis; new analysis uses exact R for whitening.'
   endif

   call section('#5')
   call get_int(local,'local')
   call get_real(obs_radius,'obs_radius')
   call get_real(trunc_std,'trunc_std')
   call get_logical(lcovsmooth,'lcovsmooth')
   call get_real(obsdamping,'obsdamping')
   if (local<0 .or. local>2) error stop 'invalid localization mode'
   if (local/=0 .and. .not.oldana) error stop 'localization is only implemented for the old analysis'
   if (local==1 .and. obs_radius<=0.0) error stop 'localization radius must be positive'
   if (trunc_std<=0.0) trunc_std=default_trunc_std
   obs_truncation=trunc_std/sqrt(real(nrens))
   if (local==2 .and. obs_truncation>=1.0) error stop 'adaptive threshold >=1; decrease trunc_std or increase nrens'
   if (lcovsmooth .and. obsdamping<1.0) error stop 'observation damping must be at least one'

   call section('#6')
   call get_real(lxa,'Lxa')
   call get_real(alpha%d1,'alpha%d1')
   call get_real(alpha%d2,'alpha%d2')
   call get_real(alpha%oa,'alpha%oa')
   call get_real(alpha%vback,'alpha%vback')
   call get_real(alpha%v,'alpha%v')
   call get_real(lxo,'Lxo')
   call get_real(omega%d1,'omega%d1')
   call get_real(omega%d2,'omega%d2')
   call get_real(omega%oa,'omega%oa')
   call get_real(omega%vback,'omega%vback')
   call get_real(omega%v,'omega%v')
   call get_real(eps,'epsilon')
   ! Optional final field: retain legacy Nyquist treatment unless explicitly enabled.
   ldiff_nyquist=.false.
   read(unit,'(a)',iostat=ios,iomsg=msg)line
   if (ios==0) then
      if (len_trim(line)>0) then
         read(line,*,iostat=ios,iomsg=msg)ldiff_nyquist
         call checked('ldiff_nyquist')
      endif
   elseif (ios>0) then
      call checked('ldiff_nyquist')
   endif
   print '(a,l1)','ldiff_nyquist= ',ldiff_nyquist
   close(unit)
   if (min(lxa,lxo,eps)<=0.0) error stop 'domain lengths and epsilon must be positive'

   omega%vback=omega%vback*lxo/lxa
   u%atmos=1.0
   dx=lxa/nx
   call execute_command_line('mkdir -p -- '//trim(outdir),exitstat=exitcode,cmdstat=i)
   if (i/=0 .or. exitcode/=0) error stop 'cannot create output directory'
   call execute_command_line('cp -- infile.in '//trim(outdir)//'/infile.in',exitstat=exitcode,cmdstat=i)
   if (i/=0 .or. exitcode/=0) error stop 'cannot archive input file'
contains
   subroutine next_line(name)
      character(len=*), intent(in) :: name
      lineno=lineno+1
      read(unit,'(a)',iostat=ios,iomsg=msg)line
      call checked(name)
   end subroutine
   subroutine checked(name)
      character(len=*), intent(in) :: name
      if (ios/=0) then
         print '(a,i0,4a)','infile.in line ',lineno,': ',name,': ',trim(msg)
         error stop 1
      endif
   end subroutine
   subroutine section(name)
      character(len=*), intent(in) :: name
      call next_line(name)
      if (line(1:len(name))/=name) then
         print '(a,i0,2a)','infile.in line ',lineno,': expected ',name
         error stop 1
      endif
   end subroutine
   subroutine get_int(x,name)
      integer, intent(out) :: x
      character(len=*), intent(in) :: name
      call next_line(name)
      read(line,*,iostat=ios,iomsg=msg)x
      call checked(name)
      print '(a,a,i0)',name,'= ',x
   end subroutine
   subroutine get_real(x,name)
      real, intent(out) :: x
      character(len=*), intent(in) :: name
      call next_line(name)
      read(line,*,iostat=ios,iomsg=msg)x
      call checked(name)
      if (.not.ieee_is_finite(x)) error stop 'nonfinite input value'
      print '(a,a,g15.7)',name,'= ',x
   end subroutine
   subroutine get_std(x,name)
      real, intent(out) :: x
      character(len=*), intent(in) :: name
      call get_real(x,name)
      if (x<0.0) error stop 'standard deviations cannot be negative'
      x=x*x
   end subroutine
   subroutine get_logical(x,name)
      logical, intent(out) :: x
      character(len=*), intent(in) :: name
      call next_line(name)
      read(line,*,iostat=ios,iomsg=msg)x
      call checked(name)
      print '(a,a,l1)',name,'= ',x
   end subroutine
   subroutine get_string(x,name)
      character(len=*), intent(out) :: x
      character(len=*), intent(in) :: name
      character(len=512) value
      call next_line(name)
      read(line,*,iostat=ios,iomsg=msg)value
      call checked(name)
      if (len_trim(value)>len(x)) error stop 'input string too long'
      x=value
      print '(a,a,a)',name,'= ',trim(x)
   end subroutine
end subroutine
end module
