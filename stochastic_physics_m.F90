!>@brief Modifications were made to the routines in the module to work
!with the MPAS software framework.  

!>@brief The module 'stochastic_physics' is for initialization and running of
!! the stochastic physics random pattern generators
module stochastic_physics_m
use mpi_f08
use kinddef, only : kind_phys, kind_dbl_prec, RKIND
use mpas_pool_routines

implicit none

private

public :: init_stochastic_physics
public :: run_stochastic_physics
public :: run_stochastic_physics_spp
public :: spp_pattern_levels

contains

!>@brief The subroutine 'init_stochastic_physics' initializes the stochastic
!!pattern genertors
!>@details It reads the stochastic physics namelist (nam_stoch and nam_sfcperts)
!allocates and polulates the necessary arrays

subroutine init_stochastic_physics(domain, levs, blksz, dtp, sppt_amp, &
         xlon, xlat, zk, mpicomm, mpiroot, iret) 
!\callgraph
!use stochy_internal_state_moa
use stochy_data_mod, only : init_stochdata,gg_lats,gg_lons,nsppt, &
                            rad2deg,INTTYP,wlon,rnlat,gis_stochy, &
                            vfact_sppt,vfact_spp,sl
use stochy_namelist_def
use spectral_transforms,only:colrad_a,latg,lonf,skeblevs
use mpi_wrapper, only : mpi_wrapper_initialize,mype,npes,is_rootpe, mp_bcst

implicit none

! Interface variables

type(domain_type),intent(inout)     :: domain
integer,              intent(in)    :: levs, mpiroot
type(MPI_Comm),       intent(in)    :: mpicomm
integer,              intent(in)    :: blksz(:)
real(kind=kind_phys), intent(in)    :: dtp
real(kind=kind_phys), intent(out)   :: sppt_amp
real(kind=kind_phys), intent(in)    :: xlon(:,:)
real(kind=kind_phys), intent(in)    :: xlat(:,:)
!real(kind=kind_phys), intent(in)    :: ak(:), bk(:) 
real(kind=kind_phys), intent(in)    :: zk(:) 
integer, intent(out)                :: iret

! Local variables
real(kind=kind_phys), parameter     :: con_pi =4.0d0*atan(1.0d0)
integer :: nblks,len
real*8 :: dx
real, allocatable :: skeb_vloc(:)
integer :: k,kflip,latghf,blk,k2,v,i
integer :: k_top(2)

! Initialize MPI and OpenMP
call mpi_wrapper_initialize(mpiroot,mpicomm)

gis_stochy%nodes = npes
gis_stochy%mype=mype
gis_stochy%nx=maxval(blksz)
nblks = size(blksz)
gis_stochy%ny=nblks
rad2deg=180.0/con_pi

! ------------------------------------------

allocate(gis_stochy%len(nblks))
allocate(gis_stochy%parent_lons(gis_stochy%nx,gis_stochy%ny))
allocate(gis_stochy%parent_lats(gis_stochy%nx,gis_stochy%ny))
do blk=1,nblks
   len=blksz(blk)
   gis_stochy%parent_lons(1:len,blk)=xlon(blk,1:len)*rad2deg
   gis_stochy%parent_lats(1:len,blk)=xlat(blk,1:len)*rad2deg
   gis_stochy%len(blk)=len
enddo

! replace
INTTYP=0 ! bilinear interpolation
call init_stochdata(domain,mype,levs,dtp,iret)

#ifdef STOCH_PHYS_DIAG
if (is_rootpe()) then
  print*, 'return value from init_stochdata():', iret
endif
#endif

! update remaining model configuration parameters from namelist
!use_zmtnblck_out=use_zmtnblck

if  (.NOT. do_sppt .AND. .NOT. do_spp) return

if (is_rootpe()) then
#ifdef STOCH_PHYS_DIAG
  print*, 'sppt_hgt_top1,2:', sppt_hgt_top1, sppt_hgt_top2 
#endif
  call find_ktop(zk, levs+1, sppt_hgt_top1, sppt_hgt_top2, k_top)
endif

#ifdef STOCH_PHYS_DIAG
if (is_rootpe()) print*, 'k_top:', k_top
#endif

call mp_bcst(k_top, 2) 

if (do_sppt) then
   allocate(vfact_sppt(levs))
   do k=1,levs
      if (k .lt. k_top(1)) then
          vfact_sppt(k) = 1.0
      elseif (k .gt. k_top(2)) then
          vfact_sppt(k) = 0.0
      elseif (k .ge. k_top(1) .and. k .le. k_top(2)) then
         vfact_sppt(k) = 1.0 - (real(k)-real(k_top(1)))/(real(k_top(2)) - real(k_top(1)))
      endif
   enddo

#ifdef STOCH_PHYS_DIAG
if (is_rootpe()) print*,'after vfact_sppt(k) computation:', vfact_sppt
if (is_rootpe()) print*, 'sppt_sfclimit:', sppt_sfclimit
#endif


   if (sppt_sfclimit) then
       do k=1,7
       vfact_sppt(k)=pbl_taper(k)
       enddo
   endif
#ifdef STOCH_PHYS_DIAG
   if (is_rootpe()) then
      do k=1,levs
         print *,'sppt vert profile',k,vfact_sppt(k)
      enddo
   endif
#endif
   sppt_amp=sqrt(SUM(sppt(1:nsppt)**2))
endif

if (do_spp) then
   if (is_rootpe()) call find_ktop(zk, levs+1, spp_hgt_top1, spp_hgt_top2, k_top)
   call mp_bcst(k_top, 2)
   allocate(vfact_spp(levs))
   do k=1,levs
      if (k .lt. k_top(1)) then
          vfact_spp(k) = 1.0
      elseif (k .gt. k_top(2)) then
          vfact_spp(k) = 0.0
      else
         vfact_spp(k) = 1.0 - (real(k)-real(k_top(1)))/(real(k_top(2)) - real(k_top(1)))
      endif
   enddo
endif


! get interpolation weights
! define gaussian grid lats and lons
latghf=latg/2
allocate(gg_lats(latg))
allocate(gg_lons(lonf))
do k=1,latghf
   gg_lats(k)=-1.0*colrad_a(latghf-k+1)*rad2deg
   gg_lats(latg-k+1)=-1*gg_lats(k)
enddo
dx=360.0/lonf
do k=1,lonf
  gg_lons(k)=dx*(k-1)
enddo
WLON=gg_lons(1)-(gg_lons(2)-gg_lons(1))
RNLAT=gg_lats(1)*2-gg_lats(2)

#ifdef STOCH_PHYS_DIAG
if (is_rootpe()) then
  print*, 'latg,lonf =', latg, lonf
  print*, 'gis_stochy%lats_nodes_a', gis_stochy%lats_nodes_a(:)
  print*, 'gis_stochy%lats_node_a', gis_stochy%lats_node_a
endif
#endif

#ifdef STOCH_PHYS_DIAG
if (is_rootpe()) print*, 'exit init_stochastic_physics, iret:', iret
#endif
end subroutine init_stochastic_physics

subroutine run_stochastic_physics(levs, kdt, blksz, sppt_wts, iret)
!subroutine run_stochastic_physics(levs, kdt, blksz, sppt_wts, sppt_wts_gg, iret)

!\callgraph
!use stochy_internal_state_mod
use stochy_data_mod, only : nshum,rpattern_sppt,nsppt, gis_stochy,vfact_sppt 
use get_stochy_pattern_mpas_mod,only : get_random_pattern_scalar
use stochy_namelist_def, only : do_sppt,nssppt,sppt_logit 
use mpi_wrapper, only: is_rootpe
implicit none

! Interface variables
integer,                  intent(in) :: levs, kdt
integer,                  intent(in) :: blksz(:)
integer,                  intent(out) :: iret 
real(kind=RKIND), intent(inout) :: sppt_wts(:,:)
!real(kind=RKIND), intent(inout) :: sppt_wts_gg(:,:)  

real(kind_dbl_prec),allocatable :: tmp_wts(:,:)
real(kind=kind_phys) :: w
integer :: k,v
integer j,ierr,i
integer :: nblks, length
logical :: do_advance_pattern

if (.NOT. do_sppt) return

! Update number of threads in shared variables in spectral_layout_mod and set block-related variables
nblks = size(blksz)

#ifdef STOCH_PHYS_DIAG
if (is_rootpe()) then
  print*, 'kdt, nssppt, nblks, blkzs(1) =', kdt, nssppt,nblks,blksz(1)
  print*, 'nsppt =', nsppt
  print*, 'sppt_logit =', sppt_logit
endif
#endif

iret = 1
allocate(tmp_wts(gis_stochy%nx,gis_stochy%ny))
if (do_sppt) then
   if (mod(kdt,nssppt) == 1 .or. nssppt == 1) then
#ifdef STOCH_PHYS_DIAG
     if (is_rootpe()) print*, 'advance pattern', kdt, nssppt
#endif
!      call get_random_pattern_scalar(rpattern_sppt,nsppt,gis_stochy,tmp_wts,sppt_wts_gg)
      call get_random_pattern_scalar(rpattern_sppt,nsppt,gis_stochy,tmp_wts)
      length=blksz(1)
      DO k=1,levs
         ! levels with the same vertical factor have the same pattern
         if (k > 1) then
            if (vfact_sppt(k) == vfact_sppt(k-1)) then
               sppt_wts(k,1:length) = sppt_wts(k-1,1:length)
               cycle
            endif
         endif
!$omp parallel do private(i,w)
         DO i=1,length
            w=tmp_wts(i,1)*vfact_sppt(k)
            if (sppt_logit) w = (2./(1.+exp(w)))-1.
            w = w+1.0
            sppt_wts(k,i) = real(w,kind=RKIND)
         ENDDO
      ENDDO
      iret = 0
   endif
endif
deallocate(tmp_wts)

end subroutine run_stochastic_physics

!>@brief The subroutine 'run_stochastic_physics_spp' advances the SPP patterns
!! every nsspp time steps and returns them on the target grid
subroutine run_stochastic_physics_spp(kdt, blksz, spp_pattern, spp_updated)

use stochy_data_mod, only : rpattern_spp,nspp,gis_stochy
use get_stochy_pattern_mpas_mod, only : get_random_pattern_spp
use stochy_namelist_def, only : do_spp,nsspp
implicit none

integer,              intent(in)    :: kdt
integer,              intent(in)    :: blksz(:)
real(kind_dbl_prec),  intent(inout) :: spp_pattern(:,:,:)
logical,              intent(out)   :: spp_updated

spp_updated = .false.
if (.NOT. do_spp) return
if (mod(kdt,nsspp) /= 1 .and. nsspp /= 1) return

call get_random_pattern_spp(rpattern_spp,nspp,gis_stochy,blksz,spp_pattern)
spp_updated = .true.

end subroutine run_stochastic_physics_spp

!>@brief The subroutine 'spp_pattern_levels' tapers, clips, and scales the SPP
!! pattern of variable v and stores it on the model levels
subroutine spp_pattern_levels(v, levs, length, spp_pattern, spp_wts)

use stochy_data_mod, only : vfact_spp
use stochy_namelist_def, only : spp_stddev_cutoff,spp_prt_list
implicit none

integer,              intent(in)    :: v, levs, length
real(kind_dbl_prec),  intent(in)    :: spp_pattern(:)
real(kind=RKIND),     intent(inout) :: spp_wts(:,:)

real(kind=kind_phys) :: w
integer :: k, i

!$omp parallel do private(i,k,w)
DO i=1,length
   DO k=1,levs
      if (spp_stddev_cutoff(v).gt.0.0) then
         w=MAX(MIN(spp_pattern(i)*vfact_spp(k),spp_stddev_cutoff(v)), &
               -1.0*spp_stddev_cutoff(v))*spp_prt_list(v)
      else
         w=spp_pattern(i)*vfact_spp(k)*spp_prt_list(v)
      endif
      spp_wts(k,i)=real(w,kind=RKIND)
   ENDDO
ENDDO

end subroutine spp_pattern_levels

subroutine find_ktop(zk, nvlsp1, hgt_top1, hgt_top2, k_top)
  real(kind=kind_phys), intent(in) :: zk(nvlsp1)
  real(kind=kind_dbl_prec), intent(in) :: hgt_top1, hgt_top2 
  integer, intent(in) :: nvlsp1
  integer, intent(out) :: k_top(2)

  integer :: k

  k_top = nvlsp1
  do k = 1, nvlsp1-1
    if (zk(k) < hgt_top1 .and. zk(k+1) >= hgt_top1) then
       k_top(1) = k
    endif
    if (zk(k) < hgt_top2 .and. zk(k+1) >= hgt_top2) then
       k_top(2) = k+1
    endif
  enddo   
 
end subroutine find_ktop

end module stochastic_physics_m
