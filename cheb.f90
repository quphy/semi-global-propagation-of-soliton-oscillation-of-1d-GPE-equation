module chebymod
 use, intrinsic :: iso_fortran_env, only: d8 => real64
contains
subroutine chebcM(fM, C)
  use, intrinsic :: iso_c_binding, only: c_ptr
  use fftw3
  implicit none

  complex(kind=d8), intent(in) , allocatable :: fM(:, :)
  complex(kind=d8), intent(out) , allocatable:: C(:, :)

  integer :: N, ncols, col, i
  real(kind=d8), allocatable :: inarr_real(:), outarr_real(:)
  real(kind=d8), allocatable :: inarr_imag(:), outarr_imag(:)
  type(C_PTR) :: plan,plan2
  real(kind=d8) :: sqrtN, sqrt2
  integer :: flags

  N = size(fM, 1)
  ncols = size(fM, 2)

  ! allocate output and temporaries
  allocate(C(N, ncols))
  allocate(inarr_real(N), outarr_real(N))
  allocate(inarr_imag(N), outarr_imag(N))

  flags = FFTW_ESTIMATE
  
  plan = fftw_plan_r2r_1d(N, inarr_real, outarr_real, FFTW_REDFT10, flags)

  do col = 1, ncols

    do i = 1, N
      inarr_real(i) = real( fM(i, col) )
    end do
    call fftw_execute_r2r(plan, inarr_real, outarr_real)

    do i = 1, N
      inarr_imag(i) = aimag( fM(i, col) )
    end do
    call fftw_execute_r2r(plan, inarr_imag, outarr_imag)


    do i = 1, N
      C(i, col) = cmplx( outarr_real(i), outarr_imag(i) )
    end do
  end do

  call fftw_destroy_plan(plan)

  deallocate(inarr_real, outarr_real, inarr_imag, outarr_imag)

  sqrt2 = sqrt(2.0_d8)


  C = C / (2.0_d8 * real(N, d8))

    do col = 1, ncols
      do i = 2, N
        C(i, col) = C(i, col) * 2.0_d8
      end do
    end do


end subroutine chebcM


  subroutine f_fun(z,t,Nt_t,tol,result)
  implicit none
  real(kind=d8),intent(in)::t(:)
  complex(kind=d8),intent(in):: z(:)
  integer, intent(in)::Nt_t
  real(kind=d8),intent(in)::tol
  complex(kind=d8),intent(out), allocatable :: result(:,:)
  real(kind=d8)::facN

  integer :: Nz,i,j,polynomi,polydeg,Ntp
  real(kind=d8)::zt
  logical :: is_big
  real(kind=d8), allocatable :: term(:,:)
  logical, allocatable :: is_not_converged(:,:)
  complex(kind=d8), allocatable :: zt_mat(:,:)
  real(kind=d8) :: eps
  real(kind=d8) :: abs_val

  eps=epsilon(1.0_d8)
  
  facN=1.0_d8
  do i=1,Nt_t
   facN=facN*real(i,d8)
  end do

  Nz=size(z)
  Ntp=size(t)

  allocate(result(Nz,Ntp),zt_mat(Nz,Ntp),term(Nz,Ntp))
  allocate(is_not_converged(Nz,Ntp))
 
  do j=1,Ntp
   do i=1,Nz
     zt_mat(i,j)=z(i)*t(j)
   end do
  end do

  do j=1,Ntp
    do i =1,Nz
      if (eps*facN/(abs(sqrt(conjg(zt_mat(i,j))*zt_mat(i,j))**Nt_t)) < tol ) then
        is_big = .true.
      else
        is_big = .false.
      end if

      if(is_big) then
        result(i,j) = exp(zt_mat(i,j))
        do polynomi=1,Nt_t
          result(i,j) = polynomi*(result(i,j) - 1.0_d8)/zt_mat(i,j)
        end do
      
      else
        result(i,j) = 1.0_d8
        term(i,j) = 1.0_d8
        polydeg = 1
        is_not_converged(i,j)=.true.
        do while (is_not_converged(i,j))
          term(i,j) = zt_mat(i,j) * term(i,j) / real(polydeg + Nt_t, d8)
          result(i,j) = result(i,j) + term(i,j)
          abs_val = abs(term(i,j))/abs(result(i,j))
          if (abs_val > eps) then
            is_not_converged(i,j) = .true.
          else
            is_not_converged(i,j) = .false.
          end if
          polydeg = polydeg + 1
        end do
      end if
    end do
  end do

  do j = 1, Ntp
    do i = 1, Nz
      result(i,j) = result(i,j) * t(j)**Nt_t
    end do
  end do

  end subroutine

 subroutine f_chebc(Nfm,Nt_t,tol,time,max_ev,min_ev,C)
   implicit none
   integer ,intent(in)::Nfm,Nt_t
   real(kind=d8),intent(in) :: tol,max_ev,min_ev
   real(kind=d8),intent(in):: time(:)
   complex(kind=d8),intent(out), allocatable :: C(:,:)
    
   complex(kind=d8):: zsamp_cheb(Nfm),zsamp(Nfm)
   real(kind=d8)::pi=dacos(-1.0_d8)
   complex(kind=d8), allocatable :: result(:,:)
   integer ::i,Ntp,j
   
   Ntp=size(time)
  
   do i=1,Nfm
   zsamp_cheb(i)=cos((2.0_d8*real(i,d8)-1)*pi/2/Nfm)
   end do
   zsamp=0.5_d8*(zsamp_cheb*(max_ev-min_ev)+max_ev+min_ev)*(0.0_d8,1.0_d8)
   
   allocate(result(Nfm,Ntp),C(Nfm,Ntp))

   call f_fun(zsamp,time,Nt_t,tol,result)

   call chebcM(result,C)

 end subroutine

end module

