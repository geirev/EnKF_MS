module m_model
   use, intrinsic :: iso_c_binding, only: c_ptr,c_null_ptr,c_associated
   use mod_dimensions, only: nx
   use mod_state, only: state,substate
   use mod_fftw3, only: fft_plan_c2r_1d,fft_plan_r2c_1d,fft_execute_c2r,fft_execute_r2c,fft_destroy_plan,&
                        FFTW_MEASURE,FFTW_UNALIGNED
   implicit none
   private
   public :: model,model_init,model_finalize,u,rh,lxo,lxa,dtout,alpha,omega,eps,ldiff_nyquist,modpar
   type(substate) u,rh
   real :: lxo,lxa
   real, parameter :: dtout=1.0,pi=3.14159265359
   type modpar
      real d1,d2,oa,vback,v
   end type
   type(modpar) :: alpha,omega
   real eps
   ! False reproduces the original zero Nyquist diffusion; true retains even derivatives.
   logical :: ldiff_nyquist=.false.
   type(c_ptr), save :: plan_c2r=c_null_ptr,plan_r2c=c_null_ptr
   complex, save :: Ga(0:nx/2),Go(0:nx/2)
   real, save :: Aa(0:nx/2),Ao(0:nx/2),Ba(0:nx/2),Bo(0:nx/2),dt2,dt32
   integer, save :: nrsteps
contains
! Call once, serially, after reading model parameters and before OpenMP work.
subroutine model_init()
   real :: scratch(0:nx-1),ka,ko,difa,difo,dt
   complex :: spectrum(0:nx/2)
   integer i
   call model_finalize()
   scratch=0.0
   spectrum=(0.0,0.0)
   ! New-array execution uses distinct per-thread arrays. UNALIGNED avoids
   ! assuming identical SIMD alignment between planning and execution buffers.
   plan_r2c=fft_plan_r2c_1d(nx,scratch,spectrum,ior(FFTW_MEASURE,FFTW_UNALIGNED))
   plan_c2r=fft_plan_c2r_1d(nx,spectrum,scratch,ior(FFTW_MEASURE,FFTW_UNALIGNED))
   if (.not.c_associated(plan_r2c) .or. .not.c_associated(plan_c2r)) error stop 'model: FFTW plan creation failed'
   nrsteps=max(1,nint(dtout/(1.0/16.0)))
   dt=dtout/real(nrsteps)
   dt2=dt/2.0
   dt32=3.0*dt/2.0
   do i=0,nx/2
      ka=2.0*pi*real(i)/lxa
      ko=2.0*pi*real(i)/lxo
      if (.not.ldiff_nyquist .and. 2*i==nx) then
         ka=0.0
         ko=0.0
      endif
      Ga(i)=-0.5*cmplx(0.0,ka)
      Go(i)=-0.5*cmplx(0.0,ko)
      if (2*i==nx) then
         Ga(i)=(0.0,0.0)
         Go(i)=(0.0,0.0)
      endif
      difa=-alpha%d1*ka**2+alpha%d2*ka**4
      difo=-omega%d1*ko**2+omega%d2*ko**4
      Aa(i)=1.0+dt2*difa
      Ao(i)=eps+dt2*difo
      Ba(i)=1.0/(1.0-dt2*difa)
      Bo(i)=1.0/(eps-dt2*difo)
   enddo
end subroutine

subroutine model_finalize()
   if (c_associated(plan_r2c)) call fft_destroy_plan(plan_r2c)
   if (c_associated(plan_c2r)) call fft_destroy_plan(plan_c2r)
   plan_r2c=c_null_ptr
   plan_c2r=c_null_ptr
end subroutine

subroutine model(mem)
   type(state), intent(inout) :: mem
   integer i,n
   real :: atmos(0:nx),ocean(0:nx),temp(0:nx-1)
   complex :: atmosfft(0:nx/2),oceanfft(0:nx/2),tempfft(0:nx/2)
   complex :: nna(0:nx/2),nn1a(0:nx/2),nno(0:nx/2),nn1o(0:nx/2)
   complex :: lina(0:nx/2),lin1a(0:nx/2),lino(0:nx/2),lin1o(0:nx/2)
   if (.not.c_associated(plan_r2c)) error stop 'model: call model_init first'
   atmos(1:nx)=mem%atmos(1:nx)
   atmos(0)=atmos(nx)
   call fft_execute_r2c(plan_r2c, atmos, atmosfft)

   ocean(1:nx)=mem%ocean(1:nx)
   ocean(0)=ocean(nx)
   call fft_execute_r2c(plan_r2c, ocean, oceanfft)

   lina(:)=(0.0,0.0)
   lino(:)=(0.0,0.0)
   nna(:)=(0.0,0.0)
   nno(:)=(0.0,0.0)


   do n=1,nrsteps
      nn1a(:)=nna(:)
      nn1o(:)=nno(:)
      lin1a(:)=lina(:)
      lin1o(:)=lino(:)

! Linear background advection
      lina(0:nx/2)=alpha%vback*Ga(0:nx/2)*atmosfft(0:nx/2)
      if (n==1) lin1a=lina

      lino(0:nx/2)=omega%vback*Go(0:nx/2)*oceanfft(0:nx/2)
      if (n==1) lin1o=lino

! Nonlinear advection
      tempfft=atmosfft
      call fft_execute_c2r(plan_c2r, tempfft, temp)
      temp(0:nx-1)=temp(0:nx-1)/real(nx)
      temp(0:nx-1)=temp(0:nx-1)*temp(0:nx-1)
      call fft_execute_r2c(plan_r2c, temp, tempfft)
      do i=0,nx/2
         nna(i)=alpha%v*Ga(i)*tempfft(i)
      enddo
      if (n==1) nn1a=nna

      tempfft=oceanfft
      call fft_execute_c2r(plan_c2r, tempfft, temp)
      temp(0:nx-1)=temp(0:nx-1)/real(nx)
      temp(0:nx-1)=temp(0:nx-1)*temp(0:nx-1)
      call fft_execute_r2c(plan_r2c, temp, tempfft)
      do i=0,nx/2
         nno(i)=omega%v*Go(i)*tempfft(i)
      enddo
      if (n==1) nn1o=nno

      do i=0,nx/2
         tempfft(i)=oceanfft(i)-atmosfft(i)
         atmosfft(i)=Ba(i)*(Aa(i)*atmosfft(i) + dt32*(nna(i)+lina(i)) - dt2*(nn1a(i)+lin1a(i)) + alpha%oa*tempfft(i) )
         oceanfft(i)=Bo(i)*(Ao(i)*oceanfft(i) + dt32*(nno(i)+lino(i)) - dt2*(nn1o(i)+lin1o(i)) - omega%oa*tempfft(i) )
      enddo

   enddo

   call fft_execute_c2r(plan_c2r, atmosfft, atmos)
   call fft_execute_c2r(plan_c2r, oceanfft, ocean)
   atmos(nx)=atmos(0)
   ocean(nx)=ocean(0)
   atmos=atmos/real(nx)
   ocean=ocean/real(nx)
   mem%atmos(1:nx)=atmos(1:nx)
   mem%ocean(1:nx)=ocean(1:nx)


end subroutine
end module
