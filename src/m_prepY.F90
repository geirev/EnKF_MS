module m_prepY
   implicit none
contains
subroutine prepY(Y,win,obs)
   use mod_state, only: state
   use mod_observation, only: observation
   real, intent(out) :: Y(:,:)
   type(state), intent(in) :: win(0:,:)
   type(observation), intent(in) :: obs(:)
   integer m,j,k,i
   if (size(Y,1)/=size(obs) .or. size(Y,2)/=size(win,2)) error stop 'prepY: invalid dimensions'
   do j=1,size(Y,2)
      do m=1,size(obs)
         k=obs(m)%tloc
         i=obs(m)%xloc
         select case(obs(m)%observed)
         case('ocean')
            Y(m,j)=win(k,j)%ocean(i)
         case('atmos')
            Y(m,j)=win(k,j)%atmos(i)
         case default
            error stop 'prepY: invalid observed component'
         end select
      enddo
   enddo
end subroutine
end module
