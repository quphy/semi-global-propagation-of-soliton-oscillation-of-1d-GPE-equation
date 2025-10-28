module funcs
 use, intrinsic:: iso_fortran_env, only : d8 => real64
 
contains
subroutine scf_init(Nx,H0,init_wf,g)
  implicit none

  integer, intent(in) :: Nx
  real(kind=d8) ,intent(in) ::H0(Nx,Nx),g
  real(kind=d8), intent(inout):: init_wf(Nx)
  real(kind=d8) :: H(Nx,Nx),energy(Nx),en
  real(kind=d8), allocatable :: work(:)
  integer :: i, j, l, lwork, info
  
  en=100
  energy=0
  j=0
  do while(abs(en-energy(1))>1e-8)
    en=energy(1)
    H=H0
    do i=1,Nx
      H(i,i)=H0(i,i)+g*init_wf(i)**2
    end do

    allocate(work(1))
    call dsyev('V','U',Nx,H,Nx,energy,work,-1,info) 
    lwork=int(work(1))
    deallocate(work)

    allocate(work(lwork))
    call dsyev('V','U',Nx,H,Nx,energy,work,lwork,info)
    deallocate(work)
    init_wf=H(:,1)
    j=j+1
  end do

end subroutine

integer function shequ(x)
 integer,intent(in)::x
 if(mod(x,2)==0) then
 shequ=x/2
 else
 shequ=x/2+1
 end if
end function



subroutine Uguess(ui,Np,Ug)
  implicit none
  real(kind=d8),intent(in) :: ui(:)
  integer,intent(in) :: Np
  complex(kind=d8),allocatable,intent(out)::Ug(:,:)
  
  integer :: Nu,j,i

  Nu=size(ui)

  allocate(Ug(Nu,Np))
   
  do j=1,Np
   do i=1,Nu
   Ug(i,j)=cmplx(ui(i),0.0_d8)
   end do
  end do

end subroutine

  function Gdiff(x, t1, u1, t2,u2) result(res)
    implicit none
    real(kind=d8), intent(in) :: x(:)
    real(kind=d8), intent(in) :: t1, t2
    complex(kind=d8), intent(in) :: u1(:),u2(:)
    complex(kind=d8), allocatable :: res(:)
    integer :: n,i

    n = size(x)

    allocate(res(n))
    do i=1,n
      res(i) = (0.0_d8, -1.0_d8) * u1(i)*( cmplx(x(i)) * cmplx((cos(t1) - cos(t2)))+ &
            conjg(u1(i))*u1(i)-conjg(u2(i))*u2(i)) 
    end do

  end function 
  
  function Gop(H,Vext,u,v) result(res)
    implicit none
    real(kind=d8),intent(in) :: H(:,:)
    real(kind=d8),intent(in) :: Vext(:)
    complex(kind=d8),intent(in) :: u(:)
    complex(kind=d8),intent(in) :: v(:)
    complex(kind=d8), allocatable :: res(:),Hreal(:,:)
    integer :: n,i,j

    n=size(u)

    allocate(res(n),Hreal(n,n))
    
    res=(0.0_d8,0.0_d8)
    Hreal=cmplx(H,0.0_d8)
    do i=1,n 
      Hreal(i,i)= Hreal(i,i)+cmplx(Vext(i),0.0_d8)+conjg(u(i))*u(i)
    end do

    do j=1,n 
      do i=1,n 
        res(j)=res(j)+Hreal(j,i)*v(i)
      end do 
    end do

  end function

  function vcheb(H,Vext,u,v,min,max,Nfm) result(M)
    implicit none
    real(kind=d8),intent(in) :: H(:,:)
    real(kind=d8),intent(in) :: Vext(:)
    complex(kind=d8),intent(in) :: u(:)
    complex(kind=d8),intent(in) :: v(:)
    real(kind=d8),intent(in) :: min,max
    integer,intent(in) :: Nfm
    complex(kind=d8),allocatable :: M(:,:)

    integer :: dim,i
    complex(kind=d8) :: min_c,max_c

    dim=size(v)
    min_c=(0.0_d8,1.0_d8)*min
    max_c=(0.0_d8,1.0_d8)*max

    allocate(M(dim,Nfm))

    M(:,1)=v
    M(:,2)=(2*(0.0_d8,-1.0_d8)*Gop(H,Vext,u,v)-(min_c+max_c)*v)/(max_c-min_c)
  
    do i=3,Nfm
       M(:,i)=2*(2*(0.0_d8,-1.0_d8)*Gop(H,Vext,u,M(:,i-1))-(min_c+max_c)*M(:,i-1))/(max_c-min_c)-M(:,i-2)
    end do

  end function

  subroutine get_u(v_vecs,time,vcheb,fcheb,u)
    implicit none
    complex(kind=d8),intent(in) :: v_vecs(:,:),vcheb(:,:),fcheb(:,:)
    real(kind=d8),intent(in) :: time(:,:)
    complex(kind=d8),intent(out) :: u(:,:)
  
    complex(kind=d8),allocatable :: fgv(:,:)
    integer :: i,j,k
    complex(kind=d8) :: zi=(0.0_d8,1.0_d8)

    i=size(vcheb,1)
    j=size(fcheb,2)
    k=size(v_vecs,2)
    allocate(fgv(i,j))  

    fgv=matmul(vcheb,fcheb)

    u=matmul(v_vecs(:, 1:k-1),cmplx(time,0.0_d8)) + fgv


  end subroutine

end module