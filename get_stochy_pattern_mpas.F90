!>@brief The module 'get_stochy_pattern_mpas_mod' contains the MPAS versions of the subroutines
!! that retrieve the SPPT and SPP random patterns on the MPAS cells
module get_stochy_pattern_mpas_mod
 use kinddef
 use spectral_transforms, only : latg, lonf, spec_to_four, rffti_stochy, rfftb_stochy
 use stochy_data_mod, only : gg_lats, gg_lons, rnlat, wlon
 use stochy_patterngenerator_mod, only: random_pattern, patterngenerator_advance
 use stochy_internal_state_mod, only: stochy_internal_state
 use mpi_wrapper, only : comm, npes
 use mpi_f08
 implicit none
 private

 public  get_random_pattern_scalar, get_random_pattern_spp

 real(kind=kind_dbl_prec), allocatable, save :: fft_table(:)

 ! bilinear interpolation from the gaussian grid to the target grid, as in stochy_la2ga
 integer, allocatable, save :: ip1(:,:), ip2(:,:), jp1(:,:), jp2(:,:), ipole(:,:)
 real(kind=kind_io8), allocatable, save :: wi1j1(:,:), wi2j1(:,:), wi1j2(:,:), wi2j2(:,:), wsumiv(:,:)

 ! gaussian grid rows sent to and received from each task for the interpolation
 integer, allocatable, save :: send_rows(:), send_counts(:), send_displs(:)
 integer, allocatable, save :: recv_rows(:), recv_counts(:), recv_displs(:)
 contains

!>@brief The subroutine 'get_random_pattern_scalar' converts spherical harmonics to the gaussian grid then interpolates to the target grid
!>@details This subroutine is for a 2-D (lat-lon) scalar field
subroutine get_random_pattern_scalar(rpattern,npatterns,&
           gis_stochy,pattern_2d)

! generate a random pattern for stochastic physics
 implicit none
 type(random_pattern), intent(inout)  :: rpattern(npatterns)
 type(stochy_internal_state)          :: gis_stochy
 integer,intent(in)::   npatterns

 integer n
 real(kind=kind_dbl_prec), dimension(lonf,gis_stochy%lats_node_a,1):: wrk2d

 real(kind=kind_dbl_prec), allocatable, dimension(:,:) :: workg
 real (kind=kind_dbl_prec)   glolal(lonf,gis_stochy%lats_node_a)
 real(kind=kind_dbl_prec) :: pattern_2d(gis_stochy%nx,gis_stochy%ny)

 glolal = 0.
 do n=1,npatterns
    call patterngenerator_advance(rpattern(n),1,.false.)
    call scalarspect_to_gaugrid(rpattern(n),gis_stochy, wrk2d,1)
    glolal = glolal + wrk2d(:,:,1)
 enddo

 allocate(workg(lonf,latg))
 call exchange_rows(glolal,gis_stochy,1,workg)

! interpolate to cube grid
   call interp_to_cells(workg,gis_stochy,gis_stochy%len,pattern_2d)
   deallocate(workg)

end subroutine get_random_pattern_scalar

!>@brief The subroutine 'get_random_pattern_spp' converts spherical harmonics
!to the gaussian grid then interpolates to the target grid
!>@details This subroutine is for a 2-D (lat-lon) scalar field
subroutine get_random_pattern_spp(rpattern,npatterns,&
           gis_stochy,blksz,pattern_3d)

! generate a random pattern for stochastic physics
 implicit none
 type(random_pattern), intent(inout)  :: rpattern(npatterns)
 type(stochy_internal_state)          :: gis_stochy
 integer,intent(in)::   npatterns
 integer,intent(in)::   blksz(:)

 integer n

 real(kind=kind_dbl_prec), allocatable, dimension(:,:,:) :: workg
 real (kind=kind_dbl_prec)   glolal(lonf,gis_stochy%lats_node_a,npatterns)
 real(kind=kind_dbl_prec) :: pattern_3d(gis_stochy%nx,gis_stochy%ny,npatterns)

 allocate(workg(lonf,latg,npatterns))
 do n=1,npatterns
    call patterngenerator_advance(rpattern(n),1,.false.)
    call scalarspect_to_gaugrid(rpattern(n),gis_stochy,   &
         glolal(:,:,n),1)
 enddo

 ! one exchange for all patterns
 call exchange_rows(glolal,gis_stochy,npatterns,workg)

! interpolate to cube grid
 do n=1,npatterns
   call interp_to_cells(workg(:,:,n),gis_stochy,blksz,pattern_3d(:,:,n))
 enddo
 deallocate(workg)

end subroutine get_random_pattern_spp

!>@brief The subroutine 'scalarspect_to_gaugrid' converts scalar spherical harmonics to a scalar on a gaussian grid
!>@details This subroutine is for a 2-D (lat-lon) scalar field
subroutine scalarspect_to_gaugrid(rpattern,gis_stochy,datag,n)
!\callgraph

      implicit none
      type(random_pattern),        intent(in)  :: rpattern
      type(stochy_internal_state), intent(in)  :: gis_stochy
      integer                 ,    intent(in)  :: n
      real(kind=kind_dbl_prec),    intent(out) :: datag(lonf,gis_stochy%lats_node_a)
! local vars
      real(kind=kind_dbl_prec) for_gr_a_1(gis_stochy%lon_dim_a,1,gis_stochy%lats_dim_a)
      real(kind=kind_dbl_prec) for_gr_a_2(lonf,1,gis_stochy%lats_dim_a)
      integer              i,k
      integer              lan,lat
      call spec_to_four(rpattern%spec_e(:,:,n), rpattern%spec_o(:,:,n), &
                  gis_stochy%plnev_a,gis_stochy%plnod_a,&
                  gis_stochy%ls_node, &
                  gis_stochy%lats_dim_a,for_gr_a_1,&
                  gis_stochy%ls_nodes,gis_stochy%max_ls_nodes,&
                  gis_stochy%lats_nodes_a,gis_stochy%global_lats_a,&
                  gis_stochy%lats_node_a,gis_stochy%ipt_lats_node_a,1)
      ! FFT table computed once instead of in every four_to_grid call
      if (.not. allocated(fft_table)) then
         allocate(fft_table(44002))
         call rffti_stochy(lonf,fft_table)
      endif
      do lan=1,gis_stochy%lats_node_a
         for_gr_a_2(1,1,lan) = for_gr_a_1(1,1,lan)
         for_gr_a_2(2:lonf,1,lan) = for_gr_a_1(3:lonf+1,1,lan)
         call rfftb_stochy(lonf,for_gr_a_2(:,1,lan),fft_table)
      enddo

      datag = 0.
      do lan=1,gis_stochy%lats_node_a
        lat      = gis_stochy%global_lats_a(gis_stochy%ipt_lats_node_a-1+lan)
          do i=1,lonf
            datag(i,lan) = for_gr_a_2(i,1,lan)
        enddo
      enddo

      return
      end subroutine scalarspect_to_gaugrid

!>@brief The subroutine 'init_interp' finds the gaussian grid points and bilinear weights of the
!! target grid points once, with the same arithmetic as stochy_la2ga
subroutine init_interp(gis_stochy)

 implicit none
 type(stochy_internal_state), intent(in) :: gis_stochy

 integer              :: i,j,ii,jx,jq,i1,i2,j1,j2
 real (kind=kind_io8) :: alamd,denom,rnume,aphi,x,y,wsum

 allocate(ip1(gis_stochy%nx,gis_stochy%ny), ip2(gis_stochy%nx,gis_stochy%ny))
 allocate(jp1(gis_stochy%nx,gis_stochy%ny), jp2(gis_stochy%nx,gis_stochy%ny))
 allocate(ipole(gis_stochy%nx,gis_stochy%ny))
 allocate(wi1j1(gis_stochy%nx,gis_stochy%ny), wi2j1(gis_stochy%nx,gis_stochy%ny))
 allocate(wi1j2(gis_stochy%nx,gis_stochy%ny), wi2j2(gis_stochy%nx,gis_stochy%ny))
 allocate(wsumiv(gis_stochy%nx,gis_stochy%ny))

 do j=1,gis_stochy%ny
    do i=1,gis_stochy%len(j)
       ! i-index and weight
       alamd = gis_stochy%parent_lons(i,j)
       if (alamd .lt. wlon)   alamd = alamd + 360.0
       if (alamd .gt. 360.0+wlon) alamd = alamd - 360.0
       i1 = lonf
       do ii=1,lonf
          if(alamd .ge. gg_lons(ii)) i1 = ii
       enddo
       if (i1 .lt. 1) i1 = lonf
       i2 = i1 + 1
       if (i2 .gt. lonf) i2 = 1
       denom     = gg_lons(i2) - gg_lons(i1)
       if(denom.lt.0.) denom = denom + 360.
       rnume = alamd - gg_lons(i1)
       if(rnume.lt.0.) rnume = rnume + 360.
       x = rnume / denom

       ! j-index and weight
       aphi = gis_stochy%parent_lats(i,j)
       if(rnlat.gt.0.) then
          jq = 0
          do jx=1,latg
             if(aphi.le.gg_lats(jx)) jq = jx
          enddo
          if(jq.ge.1 .and. jq .lt. latg) then
             j2=jq+1
             j1=jq
             y=(aphi-gg_lats(j1))/(gg_lats(j2)-gg_lats(j1))
          elseif (jq .eq. 0) then
             j2=1
             j1=1
             if(abs(90.-gg_lats(j1)).gt.0.001) then
                y=(aphi-gg_lats(j1))/(90.-gg_lats(j1))
             else
                y=0.0
             endif
          else
             j2=latg
             j1=latg
             if(abs(-90.-gg_lats(j1)).gt.0.001) then
                y=(aphi-gg_lats(j1))/(-90.-gg_lats(j1))
             else
                y=0.0
             endif
          endif
       else
          jq = latg+1
          do jx=latg,1,-1
             if(aphi.le.gg_lats(jx)) jq = jx
          enddo
          if(jq.gt.1 .and. jq .le. latg) then
             j2=jq
             j1=jq-1
             y=(aphi-gg_lats(j1))/(gg_lats(j2)-gg_lats(j1))
          elseif (jq .eq. 1) then
             j2=1
             j1=1
             if(abs(-90.-gg_lats(j1)).gt.0.001) then
                y=(aphi-gg_lats(j1))/(-90.-gg_lats(j1))
             else
                y=0.0
             endif
          else
             j2=latg
             j1=latg
             if(abs(90.-gg_lats(j1)).gt.0.001) then
                y=(aphi-gg_lats(j1))/(90.-gg_lats(j1))
             else
                y=0.0
             endif
          endif
       endif

       ip1(i,j) = i1
       ip2(i,j) = i2
       jp1(i,j) = j1
       jp2(i,j) = j2
       wi1j1(i,j) = (1.-x) * (1.-y)
       wi2j1(i,j) =     x  *( 1.-y)
       wi1j2(i,j) = (1.-x) *      y
       wi2j2(i,j) =     x  *      y
       wsum = wi1j1(i,j) + wi2j1(i,j) + wi1j2(i,j) + wi2j2(i,j)
       if(wsum.eq.0.0) then
          write(6,*) ' la2ga: error'
          stop
       endif
       wsumiv(i,j) = 1./wsum

       ! beyond the outermost gaussian latitude, one pair of points is replaced by the mean of row j1
       ipole(i,j) = 0
       if (j1 .eq. j2) then
          if ((rnlat .gt. 0.0 .and. j1 .eq. 1) .or. (rnlat .le. 0.0 .and. j1 .eq. latg)) then
             ipole(i,j) = 1
          else
             ipole(i,j) = 2
          endif
       endif
    enddo
 enddo

end subroutine init_interp

!>@brief The subroutine 'init_exchange' finds the gaussian grid rows each task needs for its
!! interpolation and the tasks that compute them
subroutine init_exchange(gis_stochy)

 implicit none
 type(stochy_internal_state), intent(in) :: gis_stochy

 integer              :: i,j,lat,node,ipt,n
 integer              :: need(latg), need_all(latg,npes)
 integer, allocatable :: my_lats(:)

 if (.not. allocated(wsumiv)) call init_interp(gis_stochy)

 ! rows used by the bilinear interpolation on this task
 need = 0
 do j=1,gis_stochy%ny
    do i=1,gis_stochy%len(j)
       need(jp1(i,j)) = 1
       need(jp2(i,j)) = 1
    enddo
 enddo
 call MPI_Allgather(need, latg, MPI_INTEGER, need_all, latg, MPI_INTEGER, comm)

 my_lats = gis_stochy%global_lats_a(gis_stochy%ipt_lats_node_a:gis_stochy%ipt_lats_node_a+gis_stochy%lats_node_a-1)
 allocate(send_counts(npes), send_displs(npes), recv_counts(npes), recv_displs(npes))
 allocate(send_rows(count(need_all(my_lats,:) == 1)), recv_rows(count(need == 1)))

 ! rows of this task needed by each task, and rows of each task needed here
 n = 0
 do node=1,npes
    send_displs(node) = n*lonf
    do j=1,gis_stochy%lats_node_a
       if (need_all(my_lats(j),node) == 1) then
          n = n + 1
          send_rows(n) = j
       endif
    enddo
    send_counts(node) = n*lonf - send_displs(node)
 enddo
 n = 0
 ipt = 1
 do node=1,npes
    recv_displs(node) = n*lonf
    do j=ipt,ipt+gis_stochy%lats_nodes_a(node)-1
       lat = gis_stochy%global_lats_a(j)
       if (need(lat) == 1) then
          n = n + 1
          recv_rows(n) = lat
       endif
    enddo
    recv_counts(node) = n*lonf - recv_displs(node)
    ipt = ipt + gis_stochy%lats_nodes_a(node)
 enddo

end subroutine init_exchange

!>@brief The subroutine 'exchange_rows' copies the gaussian grid rows each task needs for nfld
!! fields from the tasks that computed them; other rows of workg are not set
subroutine exchange_rows(glolal,gis_stochy,nfld,workg)

 implicit none
 type(stochy_internal_state), intent(in)  :: gis_stochy
 integer,                     intent(in)  :: nfld
 real(kind=kind_dbl_prec),    intent(in)  :: glolal(lonf,gis_stochy%lats_node_a,nfld)
 real(kind=kind_dbl_prec),    intent(out) :: workg(lonf,latg,nfld)

 real(kind=kind_dbl_prec), allocatable :: sendbuf(:,:,:), recvbuf(:,:,:)
 integer :: n

 if (.not. allocated(recv_rows)) call init_exchange(gis_stochy)

 allocate(sendbuf(lonf,nfld,size(send_rows)), recvbuf(lonf,nfld,size(recv_rows)))
 do n=1,size(send_rows)
    sendbuf(:,:,n) = glolal(:,send_rows(n),:)
 enddo
 call MPI_Alltoallv(sendbuf, send_counts*nfld, send_displs*nfld, MPI_DOUBLE_PRECISION, &
                    recvbuf, recv_counts*nfld, recv_displs*nfld, MPI_DOUBLE_PRECISION, comm)
 do n=1,size(recv_rows)
    workg(:,recv_rows(n),:) = recvbuf(:,:,n)
 enddo
 deallocate(sendbuf, recvbuf)

end subroutine exchange_rows

!>@brief The subroutine 'interp_to_cells' interpolates a global gaussian grid field to the first
!! blksz(j) target grid points of each block j with the weights from init_interp
subroutine interp_to_cells(workg,gis_stochy,blksz,pattern_2d)

 implicit none
 real(kind=kind_io8),         intent(in)  :: workg(lonf,latg)
 type(stochy_internal_state), intent(in)  :: gis_stochy
 integer,                     intent(in)  :: blksz(:)
 real(kind=kind_dbl_prec),    intent(out) :: pattern_2d(gis_stochy%nx,gis_stochy%ny)

 integer              :: i,j
 real (kind=kind_io8) :: rowmean

 if (.not. allocated(wsumiv)) call init_interp(gis_stochy)

 do j=1,gis_stochy%ny
    pattern_2d(:,j) = 0
    do i=1,blksz(j)
       select case (ipole(i,j))
       case (0)
          pattern_2d(i,j) = (wi1j1(i,j)*workg(ip1(i,j),jp1(i,j)) + wi2j1(i,j)*workg(ip2(i,j),jp1(i,j)) + &
                             wi1j2(i,j)*workg(ip1(i,j),jp2(i,j)) + wi2j2(i,j)*workg(ip2(i,j),jp2(i,j)))  &
                          *wsumiv(i,j)
       case (1)
          rowmean = row_mean(workg(:,jp1(i,j)))
          pattern_2d(i,j) = (wi1j1(i,j)*rowmean             + wi2j1(i,j)*rowmean             + &
                             wi1j2(i,j)*workg(ip1(i,j),jp2(i,j)) + wi2j2(i,j)*workg(ip2(i,j),jp2(i,j)))  &
                          *wsumiv(i,j)
       case (2)
          rowmean = row_mean(workg(:,jp1(i,j)))
          pattern_2d(i,j) = (wi1j1(i,j)*workg(ip1(i,j),jp1(i,j)) + wi2j1(i,j)*workg(ip2(i,j),jp1(i,j)) + &
                             wi1j2(i,j)*rowmean             + wi2j2(i,j)*rowmean)             &
                          *wsumiv(i,j)
       end select
    enddo
 enddo

end subroutine interp_to_cells

!>@brief The function 'row_mean' is the mean of one gaussian grid row, as in stochy_la2ga
function row_mean(row)

 implicit none
 real(kind=kind_io8), intent(in) :: row(lonf)
 real(kind=kind_io8)             :: row_mean
 integer                         :: i

 row_mean = 0.
 do i=1,lonf
    row_mean = row_mean + row(i)
 enddo
 row_mean = row_mean / lonf

end function row_mean

end module get_stochy_pattern_mpas_mod
