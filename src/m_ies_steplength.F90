module m_ies_steplength
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
contains
logical function accept_trial(cost,accepted_cost,steplength)
   real, intent(in) :: cost,accepted_cost
   real, intent(inout) :: steplength
   accept_trial=ieee_is_finite(cost)
   if (accept_trial) accept_trial=cost<=accepted_cost
   if (.not.accept_trial) then
      steplength=0.5*steplength
      print '(a,f10.4)','IES: trial rejected; new steplength=',steplength
   endif
end function
end module
