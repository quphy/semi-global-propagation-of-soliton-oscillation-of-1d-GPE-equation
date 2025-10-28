program sg_gpe
 
  !The motivation for writing this program is to study and reproduce the evolutionary 
  !algorithm of nonlinear and explicit time-dependent Hamiltonian systems. Considering
  !I don't have much background on Gross–Pitaevskii equation and Bose-Einstein condensate, 
  !I only write the evolution part in the program without any code for extracting 
  !dynamical quantities and doing anlaysis

  use, intrinsic:: iso_fortran_env, only : d8 => real64 ,d16=> real128
  use fftw3
  use chebymod
  use funcs
  use polynom
  implicit none
  
  real(kind=d8) :: pi=dacos(-1.0_d8)
  complex(kind=d8) :: zi=(0.0_d8,1.0_d8)

  integer :: Nx, Nt, Nt_t, Ncheb, Niter, Niter1st
  real(kind=d8) :: Ttot, tol, L, g 
  real(kind=d8) :: dx, dt,max_ev,min_ev
  
  real(kind=d8), allocatable :: x(:),p(:),time(:)
  real(kind=d8), allocatable :: V(:),T(:),init_wf(:)
  complex(kind=d8), allocatable :: Vmat(:,:),Tmat(:,:),s_ext(:,:)
  real(kind=d8), allocatable :: H(:,:), tcheb(:), t_ts(:)
  real(kind=d8), allocatable :: t_2ts(:), propagation_grid(:)
  real(kind=d8), allocatable :: t_test_big(:), t_test_small(:)
  complex(kind=d8), allocatable :: C_comp(:,:),C_ts(:,:),C_next(:,:)
  real(kind=d8), allocatable :: tM_comp(:,:), tM_ts(:,:),tM_next(:,:)
  real(kind=d8), allocatable :: Cr2t(:,:),  time_thisiter(:),prob(:,:)
  complex(kind=d8),allocatable :: Ug(:,:),Unew(:,:), v_vecs(:,:), Ulast(:,:)
  complex(kind=d16),allocatable :: Ctaylor(:,:),Cnewton(:,:)
  complex(kind=d8),allocatable :: s_ext_testpoint(:), wf(:,:),V_cheb(:,:)
  integer,allocatable :: index_sext(:),idx(:)

  type(C_PTR) :: plan
  real(kind=d8) :: t_tepoint, reldif,sumu
  integer :: index_tmid, iiter
  integer :: i, j, k, ll  

  !meaning of these parameters are available in the input file
  read*, Nx, Nt, Nt_t, Ncheb, Niter, Niter1st
  read*, Ttot, g, tol, L,max_ev,min_ev

  allocate(x(Nx),p(Nx),V(Nx),T(Nx))
  allocate(Vmat(Nx,Nx),Tmat(Nx,Nx),H(Nx,Nx))
  dx=L/Nx
   
  !define the x grid and corresponding p grid with dft
  !define the corresponding V and T eigenvalue matrix
  do i=1,Nx
   x(i)=-L/2.0_d8+(i-1)*dx
   p(i)=(i-1)*(2.0_d8*pi/L)
    if(i>=Nx/2+1) then
     p(i)=p(i)-2.0_d8*pi/dx
    end if
   V(i)=x(i)**2/2
   T(i)=p(i)**2/2
   do k=1,Nx
    if(k==i) then
    Vmat(i,i)=cmplx(V(i))
    Tmat(i,i)=cmplx(T(i))
    else
    Vmat(i,k)=(0.0_d8,0.0_d8)
    Vmat(k,i)=(0.0_d8,0.0_d8)
    Tmat(i,k)=(0.0_d8,0.0_d8)
    Tmat(k,i)=(0.0_d8,0.0_d8)
    end if
   end do
  end do
  
  ! get the T matrix in x space using dft 
  do i=1,Nx
   plan = fftw_plan_dft_1d(Nx, Tmat(:,i), Tmat(:,i), -1, 64)
   call fftw_execute_dft(plan, Tmat(:,i), Tmat(:,i))
   call fftw_destroy_plan(plan)
  end do
  
  Tmat = transpose(conjg(Tmat))

  do i = 1,Nx
   plan = fftw_plan_dft_1d(Nx, Tmat(:,i), Tmat(:,i), -1, 64)
   call fftw_execute_dft(plan, Tmat(:,i), Tmat(:,i))
   call fftw_destroy_plan(plan)
  end do

  Tmat=Tmat/Nx

  !get the hamitonian in x space
  H=real(Tmat+Vmat,d8)

  !get the init wavefunction using scf
  allocate(init_wf(Nx),wf(Nx,Nt+1),prob(Nx,Nt+1))
  init_wf=0
  call scf_init(Nx,H,init_wf,g)
  wf(:,1)=init_wf
  do i=1,Nx
   prob(i,1)=real(conjg(wf(i,1))*wf(i,1))
  end do

  !get the time grid of propagation
  dt=Ttot/Nt
  allocate(time(Nt+1))
  do i=1,Nt+1
    time(i)=(i-1)*dt
  end do
  index_tmid=shequ(Nt_t)


  !chebyshev point of each step
  allocate(tcheb(Nt_t),t_ts(Nt_t))
  do i=1,Nt_t
  tcheb(i)=-cos((i-1)*pi/(Nt_t-1))
  t_ts(i)=0.5*(tcheb(i)+1)*dt
  end do
  t_tepoint=(t_ts(index_tmid)+t_ts(index_tmid+1))/2
  
  allocate(t_2ts(2*Nt_t+1),propagation_grid(Nt*Nt_t+1))
  
  do i=1,Nt_t
    t_2ts(i)=t_ts(i)
  end do

  t_2ts(Nt_t+1)=t_tepoint

  do i=Nt_t+2,2*Nt_t
    t_2ts(i)=dt+t_ts(i-Nt_t)
  end do

  t_2ts(2*Nt_t+1)=t_tepoint+dt

  allocate(t_test_big(Nt),t_test_small(Nt_t))
  
  do i =1,Nt
    t_test_big(i)=time(i)
  end do

  do i=1,Nt_t-1
    t_test_small(i)=t_ts(i)
  end do
    t_test_small(Nt_t)=t_tepoint
  
  k=1
  do i=1,Nt
    do j=1,Nt_t
      propagation_grid(k)=t_test_big(i)+t_test_small(j)
      k=k+1
    end do
  end do  
   
  propagation_grid(Nt*Nt_t+1)=time(Nt+1)
 
 
 !compute the coefficients for the chebyshev expansion in the interior time points
  allocate(C_comp(Ncheb,2*Nt_t),C_ts(Ncheb,Nt_t),C_next(Ncheb,Nt_t))

  call f_chebc(Ncheb,Nt_t,tol,t_2ts(2:2*Nt_t+1),max_ev,min_ev,C_comp)

  C_ts=C_comp(:,1:Nt_t)
  C_next=C_comp(:,Nt_t+1:2*Nt_t)
 


  !compute the matrix of taylor polynomials
  allocate(tM_comp(Nt_t,2*Nt_t),tM_ts(Nt_t,Nt_t),tM_next(Nt_t,Nt_t))
  call maketm(t_2ts(2:2*Nt_t+1),Nt_t,tM_comp)
  tM_ts=tM_comp(:,1:Nt_t)
  tM_next=tM_comp(:,Nt_t+1:2*Nt_t)  


  !transform to taylor-like form
  allocate(Cr2t(Nt_t,Nt_t))
  call transtylor(t_ts,dt,Cr2t)
  do i=8,9
    do j=1,9

    enddo
    enddo
  allocate(s_ext(Nx,Nt_t+1),index_sext(Nt_t),v_vecs(Nx,Nt_t+1))
  s_ext=(0.0_d8,0.0_d8)
  v_vecs=(0.0_d8,0.0_d8)
  
  do i=1,Nt_t
    if (i<index_tmid) then
      index_sext(i)=i
    else
      index_sext(i)=i+1
    end if
  end do
  
  allocate(Ug(Nx,Nt_t+1),Unew(Nx,Nt_t+1),Ulast(Nx,Nt_t+1))
  call Uguess(init_wf,Nt_t+1,Ug)

  Unew=(0.0_d8,0.0_d8)

 
 !start popagation
  allocate(time_thisiter(Nt_t+1),idx(Nt_t+1),Cnewton(Nx,Nt_t),Ctaylor(Nx,Nt_t))
  allocate(V_cheb(Nx,Ncheb),s_ext_testpoint(Nx))

  do i=1,Nt
    
    do j=1, Nt_t+1
     if(j<Nt_t) then
       idx(j)=(i-1)*Nt_t+j
     else if(j==Nt_t)then
       idx(j)=(i-1)*Nt_t+j+1
     else
       idx(j)=(i-1)*Nt_t+j-1
     end if
    end do
    
    do j=1,Nt_t+1
      time_thisiter(j)=propagation_grid(idx(j))
      
    end do
    
    Ulast=Ug
    Unew(:, 1) = Ulast(:, 1)
    v_vecs(:, 1) = Ulast(:, 1)
    
    !start iteration
    iiter=0
    reldif=1.0_d8

    do while(reldif > tol .AND. ((i > 1 .AND. iiter < Niter) .OR. (i == 1 .AND. iiter < Niter1st)))
      !Calculate the s_ext 
      do j=1,Nt_t    
        s_ext(:,index_sext(j))=Gdiff(x,time_thisiter(index_sext(j)),Ulast(:,index_sext(j)),time_thisiter(index_tmid),Ulast(:,index_tmid))
      end do

      Cnewton=0
      call divdif(t_ts*4.0_d8/dt,s_ext(:,1:Nt_t),Cnewton)
      Ctaylor=0
      Ctaylor(:, 1) = Cnewton(:, 1)

      do j=2,Nt_t
            Ctaylor(:,1:j)=Ctaylor(:, 1:j) + matmul(reshape(Cnewton(:, j), (/Nx,1/)) ,reshape(Cr2t(j,1:j), (/1,j/)))
      end do
    

      do j=2,Nt_t+1
        v_vecs(:,j)=(-zi*Gop(H,x*cos(time_thisiter(index_tmid)), &
                            Ulast(:, index_tmid), &
                            v_vecs(:, j-1))+Ctaylor(:,j-1))/real(j-1)
      end do


      V_cheb=vcheb(H,x*cos(time_thisiter(index_tmid)), &
                            Ulast(:, index_tmid), &
                            v_vecs(:, Nt_t+1),min_ev,max_ev,Ncheb)
      call get_u(v_vecs,tM_ts,V_cheb,C_ts,Unew(:, 2:(Nt_t+1)))

      s_ext_testpoint = Cnewton(:, Nt_t)
      
      do j = (Nt_t-1),1,1
        s_ext_testpoint = Cnewton(:, j) + (4/dt)*(t_tepoint - t_ts(j))*s_ext_testpoint
      end do
      reldif=real(dot_product(conjg(Unew(:, Nt_t)-Ulast(:, Nt_t)), (Unew(:, Nt_t)-Ulast(:, Nt_t))))  &
              /real(dot_product(conjg(Ulast(:, Nt_t)),Ulast(:, Nt_t)))
      Ulast=Unew
      iiter=iiter+1

    end do
    sumu=0.0
    do k=1,Nx
      sumu=sumu+real(Unew(k, Nt_t)*conjg(Unew(k, Nt_t)))
    end do
    Ug(:, 1) = Unew(:, Nt_t)
    call get_u(v_vecs,tM_next,V_cheb,C_next,Ug(:, 2:(Nt_t+1)))
    wf(:,i+1)=Unew(:,Nt_t)
    do j=1,Nx
      prob(j,i+1)=real(conjg(wf(j,i+1))*wf(j,i+1))
    end do
  end do
  

  !extraction and analysis of physical quantity, TBC
  open(111,file='probability_wf_square_per_1a.u.time',status='unknown')
   write(111,*) x
   do i=0,Nt,20
    write(111,*) prob(:,i+1)
   end do
  close(111)  
  
end program
