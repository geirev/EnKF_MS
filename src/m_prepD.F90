module m_prepD
   implicit none
contains
subroutine prepD(obs,D,winref,nrobs,tini,tfin,obsoloc,obsaloc,obsotimes,obsatimes)
   use mod_state, only: state
   use mod_observation, only: observation
   use m_readinfile, only: nrt,nrens,nro,nra,obsvar
   use m_pertE, only: pertE
   integer, intent(in) :: nrobs,tini,tfin
   type(state), intent(in) :: winref(0:nrt)
   integer, intent(in) :: obsoloc(nro),obsaloc(nra),obsotimes(nrt),obsatimes(nrt)
   type(observation), intent(out) :: obs(nrobs)
   real, intent(out) :: D(nrobs,nrens)
   real :: noise(nrobs,1)
   integer i,k,m,mm,j

   m=0
   do i=1,nrt
      k=obsotimes(i)
      if (tini<k .and. k<=tfin) then
         do mm=1,nro
            m=m+1
            obs(m)=observation(winref(k)%ocean(obsoloc(mm)),obsvar%ocean,obsoloc(mm),k,'ocean')
         enddo
      endif
      k=obsatimes(i)
      if (tini<k .and. k<=tfin) then
         do mm=1,nra
            m=m+1
            obs(m)=observation(winref(k)%atmos(obsaloc(mm)),obsvar%atmos,obsaloc(mm),k,'atmos')
         enddo
      endif
   enddo
   if (m/=nrobs) error stop 'prepD: observation count mismatch'
   call pertE(noise,obs,.false.)
   do m=1,nrobs
      obs(m)%d=obs(m)%d+noise(m,1)
   enddo
   do j=1,nrens
      D(:,j)=obs%d
   enddo
end subroutine
end module
