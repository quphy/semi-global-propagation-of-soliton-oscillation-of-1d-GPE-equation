module polynom
 use, intrinsic:: iso_fortran_env, only : d8 => real64,d16=> real128
 
contains
subroutine maketm(time,Nt_t,tM)
 implicit none
 real(kind=d8),intent(in):: time(:)
 integer,intent(in)::Nt_t
 real(kind=d8),intent(out),allocatable ::tM(:,:)
 
 integer:: Ntp,i,j

 Ntp=size(time)
 
 allocate(tM(Nt_t,Ntp))

 tM(1,:)=1.0_d8
 do i=2,Nt_t
  do j=1,Ntp
    tM(i,j)=time(j)*tM(i-1,j)
  end do
 end do

 end subroutine

 subroutine transtylor(x,D,Q)
 implicit none
 real(kind=d8),intent(in) :: x(:),D 
 real(kind=d8),intent(out),allocatable :: Q(:,:)
 
 integer :: Nl,i,j
 real(kind=d8) :: Dfactor

 Nl=size(x)
 Dfactor=4.0_d8/D

 allocate(Q(Nl,Nl))
 
 Q=0.0_d8
 Q(1,1)=1.0_d8

 do i=2,Nl
   Q(i,1)=-Dfactor*x(i-1)*Q(i-1,1)
   do j=2,i-1
   Q(i,j)=( Q(i-1,j-1) - x(i-1) * Q(i-1,j) ) * Dfactor
   end do 
   Q(i,i)=Q(i-1,i-1)*Dfactor
  end do

 end subroutine

 subroutine divdif(z, fz, polcoef)
 !the number is very small, so I have to compare it with epsilon, maybe 
 !next version, I will try to fixed the numerical scale problem
    implicit none
    real(kind=d8), intent(in)  :: z(:)           
    complex(kind=d8), intent(in)  :: fz(:, :)       
    complex(kind=d16), allocatable, intent(out) :: polcoef(:, :)  
    complex(kind=d16), allocatable :: diagonal(:, :)
    integer :: n1, n2
    integer :: i, j

    n1 = size(fz, 1)
    n2 = size(fz, 2)

    allocate(polcoef(n1, n2),diagonal(n1,n2))
    polcoef=0
    diagonal=0
    polcoef(:,1) = fz(:,1)
    diagonal(:,1) = fz(:,1)

    do i = 2, n2
        diagonal(:, i) = fz(:, i)
        do j = i-1, 1, -1
            diagonal(:, j) = (diagonal(:, j+1) - diagonal(:, j))/( z(i) - z(j))
        end do
        polcoef(:, i) = diagonal(:, 1)
    end do
  
  
end subroutine 


end module