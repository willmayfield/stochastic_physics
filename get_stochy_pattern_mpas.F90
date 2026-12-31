!>@brief The module 'get_stochy_pattern_mpas_mod' contains the MPAS versions of the subroutines
!! that retrieve the SPPT and SPP random patterns on the MPAS cells
module get_stochy_pattern_mpas_mod
 use kinddef
 use spectral_transforms, only : latg, latg2, lonf, jcap, ls_dim, ls_max_node, len_trie_ls, len_trio_ls, &
                                 lat1s_a, rffti_stochy, rfftb_stochy
 use stochy_data_mod, only : gg_lats, gg_lons, rnlat, wlon
 use stochy_patterngenerator_mod, only: random_pattern, ndimspec
 use mersenne_twister, only: random_gauss
 use stochy_internal_state_mod, only: stochy_internal_state
 use mpi_wrapper, only : comm, npes, mype, mp_alltoall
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

 ! gaussian grid rows needed by any task, and the range of their hemispheric row index
 logical, allocatable, save :: lat_needed(:)
 integer, save :: ipt_lo, ipt_hi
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
 real(kind=kind_dbl_prec), dimension(lonf,gis_stochy%lats_node_a,npatterns):: wrk2d

 real(kind=kind_dbl_prec), allocatable, dimension(:,:) :: workg
 real (kind=kind_dbl_prec)   glolal(lonf,gis_stochy%lats_node_a)
 real(kind=kind_dbl_prec) :: pattern_2d(gis_stochy%nx,gis_stochy%ny)

 do n=1,npatterns
    call patterngenerator_advance(rpattern(n),1,.false.)
 enddo
 call scalarspect_to_gaugrid(rpattern,npatterns,gis_stochy,wrk2d)
 glolal = 0.
 do n=1,npatterns
    glolal = glolal + wrk2d(:,:,n)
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
 enddo
 call scalarspect_to_gaugrid(rpattern,npatterns,gis_stochy,glolal)

 ! one exchange for all patterns
 call exchange_rows(glolal,gis_stochy,npatterns,workg)

! interpolate to cube grid
 do n=1,npatterns
   call interp_to_cells(workg(:,:,n),gis_stochy,blksz,pattern_3d(:,:,n))
 enddo
 deallocate(workg)

end subroutine get_random_pattern_spp

!>@brief The subroutine 'getnoise' is getnoise of stochy_patterngenerator_mod, computing only the
!! gaussian random numbers of the spectral coefficients used by this task
 subroutine getnoise(rpattern,noise_e,noise_o)
!\callgraph
   real(kind_dbl_prec), intent(out) :: noise_e(len_trie_ls,2)
   real(kind_dbl_prec), intent(out) :: noise_o(len_trio_ls,2)
   ! generate white noise with unit variance in spectral space
   type(random_pattern), intent(inout) :: rpattern
   real(kind_dbl_prec) :: noise(2*ndimspec)
   logical :: need(2*ndimspec)
   integer nm,nn
   ! the whole random sequence is drawn, but only the subset values are computed
   need = .false.
   do nn=1,len_trie_ls
      nm = rpattern%idx_e(nn)
      if (nm == 0) cycle
      need(nm) = .true.; need(ndimspec+nm) = .true.
   enddo
   do nn=1,len_trio_ls
      nm = rpattern%idx_o(nn)
      if (nm == 0) cycle
      need(nm) = .true.; need(ndimspec+nm) = .true.
   enddo
   call random_gauss(noise,need,rpattern%rstate)
   noise(1) = 0.; noise(ndimspec+1) = 0.
   noise = noise*sqrt(1./jcap)
   noise_e = 0.; noise_o = 0.
   ! subset
   do nn=1,len_trie_ls
      nm = rpattern%idx_e(nn)
      if (nm == 0) cycle
      noise_e(nn,1) = noise(nm)/sqrt(2.*rpattern%degree(nm)+1)
      noise_e(nn,2) = noise(ndimspec+nm)/sqrt(2.*rpattern%degree(nm)+1)
      if (rpattern%order(nm) .eq. 0) then
        noise_e(nn,1) = sqrt(2.)*noise_e(nn,1)
        noise_e(nn,2) = 0.
      endif
   enddo
   do nn=1,len_trio_ls
      nm = rpattern%idx_o(nn)
      if (nm == 0) cycle
      noise_o(nn,1) = noise(nm)/sqrt(2.*rpattern%degree(nm)+1)
      noise_o(nn,2) = noise(ndimspec+nm)/sqrt(2.*rpattern%degree(nm)+1)
      if (rpattern%order(nm) .eq. 0) then
        noise_o(nn,1) = sqrt(2.)*noise_o(nn,1)
        noise_o(nn,2) = 0.
      endif
   enddo
 end subroutine getnoise

!>@brief The subroutine 'patterngenerator_advance' is patterngenerator_advance of
!! stochy_patterngenerator_mod, with the getnoise above
 subroutine patterngenerator_advance(rpattern,k,skeb_first_call)
!\callgraph

    ! advance 1st-order autoregressive process with
    ! specified autocorrelation (phi) and variance spectrum (spectrum)
    real(kind_dbl_prec) :: noise_e(len_trie_ls,2)
    real(kind_dbl_prec) :: noise_o(len_trio_ls,2)
    type(random_pattern), intent(inout) :: rpattern
    logical, intent(in) :: skeb_first_call
    integer j,l,n,nn,nm,k,k2
    call getnoise(rpattern,noise_e,noise_o)
    if (k.GT.1.AND.skeb_first_call) then
       k2=k-1
    else
       k2=k
    endif
    do nn=1,len_trie_ls
       nm = rpattern%idx_e(nn)
       if (nm == 0) cycle
       rpattern%spec_e(nn,1,k) =  rpattern%phi*rpattern%spec_e(nn,1,k2) + &
       rpattern%stdev*sqrt(1.-rpattern%phi**2)*rpattern%varspectrum(nm)*noise_e(nn,1)
       rpattern%spec_e(nn,2,k) =  rpattern%phi*rpattern%spec_e(nn,2,k2) + &
       rpattern%stdev*sqrt(1.-rpattern%phi**2)*rpattern%varspectrum(nm)*noise_e(nn,2)
    enddo
    do nn=1,len_trio_ls
       nm = rpattern%idx_o(nn)
       if (nm == 0) cycle
       rpattern%spec_o(nn,1,k) =  rpattern%phi*rpattern%spec_o(nn,1,k2) + &
       rpattern%stdev*sqrt(1.-rpattern%phi**2)*rpattern%varspectrum(nm)*noise_o(nn,1)
       rpattern%spec_o(nn,2,k) =  rpattern%phi*rpattern%spec_o(nn,2,k2) + &
       rpattern%stdev*sqrt(1.-rpattern%phi**2)*rpattern%varspectrum(nm)*noise_o(nn,2)
    enddo
 end subroutine patterngenerator_advance

!>@brief The subroutine 'scalarspect_to_gaugrid' converts scalar spherical harmonics to a scalar on a gaussian grid
!>@details This subroutine is for a 2-D (lat-lon) scalar field
subroutine scalarspect_to_gaugrid(rpattern,npatterns,gis_stochy,datag)
!\callgraph

      implicit none
      type(random_pattern),        intent(in)  :: rpattern(npatterns)
      type(stochy_internal_state), intent(in)  :: gis_stochy
      integer                 ,    intent(in)  :: npatterns
      real(kind=kind_dbl_prec),    intent(out) :: datag(lonf,gis_stochy%lats_node_a,npatterns)
! local vars
      real(kind=kind_dbl_prec) flnev(len_trie_ls,2,npatterns)
      real(kind=kind_dbl_prec) flnod(len_trio_ls,2,npatterns)
      real(kind=kind_dbl_prec) for_gr_a_1(gis_stochy%lon_dim_a,npatterns,gis_stochy%lats_dim_a)
      real(kind=kind_dbl_prec) for_gr_a_2(lonf,npatterns,gis_stochy%lats_dim_a)
      integer              i,n
      integer              lan,lat
      if (.not. allocated(lat_needed)) call init_exchange(gis_stochy)
      do n=1,npatterns
         flnev(:,:,n) = rpattern(n)%spec_e(:,:,1)
         flnod(:,:,n) = rpattern(n)%spec_o(:,:,1)
      enddo
      call spec_to_four_mpas(flnev, flnod, &
                  gis_stochy%plnev_a,gis_stochy%plnod_a,&
                  gis_stochy%ls_node, &
                  gis_stochy%lats_dim_a,for_gr_a_1,&
                  gis_stochy%ls_nodes,gis_stochy%max_ls_nodes,&
                  gis_stochy%lats_nodes_a,gis_stochy%global_lats_a,&
                  gis_stochy%lats_node_a,gis_stochy%ipt_lats_node_a,npatterns)
      ! FFT table computed once instead of in every four_to_grid call
      if (.not. allocated(fft_table)) then
         allocate(fft_table(44002))
         call rffti_stochy(lonf,fft_table)
      endif
      do lan=1,gis_stochy%lats_node_a
         lat = gis_stochy%global_lats_a(gis_stochy%ipt_lats_node_a-1+lan)
         if (.not. lat_needed(lat)) cycle
         do n=1,npatterns
            for_gr_a_2(1,n,lan) = for_gr_a_1(1,n,lan)
            for_gr_a_2(2:lonf,n,lan) = for_gr_a_1(3:lonf+1,n,lan)
            call rfftb_stochy(lonf,for_gr_a_2(:,n,lan),fft_table)
         enddo
      enddo

      datag = 0.
      do n=1,npatterns
        do lan=1,gis_stochy%lats_node_a
          lat = gis_stochy%global_lats_a(gis_stochy%ipt_lats_node_a-1+lan)
          if (.not. lat_needed(lat)) cycle
          do i=1,lonf
            datag(i,lan,n) = for_gr_a_2(i,n,lan)
          enddo
        enddo
      enddo

      return
      end subroutine scalarspect_to_gaugrid

!>@brief The subroutine 'spec_to_four_mpas' is spec_to_four with one dgemm per pattern, as in
!! spec_to_four with nvars=1, and one alltoall for all patterns; only the latitudes in
!! lat_needed are computed and sent
      subroutine spec_to_four_mpas(flnev,flnod,plnev,plnod, &
                               ls_node,                &
                               workdim,four_gr,        &
                               ls_nodes,max_ls_nodes,  &
                               lats_nodes,global_lats, &
                               lats_node,ipt_lats_node, &
                               nvars )
!

      implicit none
!
#ifdef CESMCOUPLED
      external dgemm
#else
      external esmf_dgemm
#endif
!     
      integer, intent(in)     :: nvars
      real(kind=kind_dbl_prec) flnev(len_trie_ls,2,nvars)
      real(kind=kind_dbl_prec) flnod(len_trio_ls,2,nvars)
!
      real(kind=kind_dbl_prec) plnev(len_trie_ls,latg2)
      real(kind=kind_dbl_prec) plnod(len_trio_ls,latg2)
!
      integer              ls_node(ls_dim,3)
!
!    local scalars
!    -------------
!
      integer              j, l, lat, lat1, n, kn, n2,indev,indod
!
!    local arrays
!    ------------
!
      real(kind=kind_dbl_prec), dimension(2,latg2,nvars) ::  apev, apod
!
      integer              workdim, lats_node, ipt_lats_node
!
      real(kind=kind_dbl_prec) four_gr(lonf+2,nvars,workdim)
!
      integer              ls_nodes(ls_dim,npes)
      integer, dimension(npes) :: max_ls_nodes, lats_nodes
      integer, dimension(latg)  :: global_lats
      real(kind=4),target,dimension(2,nvars,ls_dim*workdim,npes)::  workr,works
      real(kind=4),pointer:: work1dr(:),work1ds(:)
      integer, dimension(npes) :: kpts, kptr, sendcounts, recvcounts,  sdispls
!
      integer              ilat,ipt_ls, lmax,lval,jj,nv
      integer              node,arrsz,nvar
      integer              ilat_list(npes)
!
!    statement functions
!    -------------------
!
      integer              indlsev, jbasev, indlsod, jbasod
!
      include 'function_indlsev'
      include 'function_indlsod'
!
      real(kind=kind_dbl_prec), parameter ::  cons0=0.0d0, cons1=1.0d0
!
      n2=2*nvars
      arrsz=n2*ls_dim*workdim*npes
      kpts   = 0
!
      do j = 1, ls_max_node
!
        l = ls_node(j,1)
        jbasev = ls_node(j,2)
        jbasod = ls_node(j,3)

        indev  = indlsev(l,l)
        indod  = indlsod(l+1,l)
!
        lat1 = max(lat1s_a(l),ipt_lo)

        ! even and odd sums for each pattern, with the same dgemm as spec_to_four with nvars=1
        do nvar=1,nvars
          if (lat1 > ipt_hi) exit
#ifdef CESMCOUPLED
          call dgemm('t', 'n', 2, ipt_hi-lat1+1, (jcap+3-l)/2, &
#else
          call esmf_dgemm('t', 'n', 2, ipt_hi-lat1+1, (jcap+3-l)/2, &
#endif
                          cons1, flnev(indev,1,nvar), len_trie_ls, plnev(indev,lat1), &
                          len_trie_ls, cons0,  apev(1,lat1,nvar), 2 )
#ifdef CESMCOUPLED
          call dgemm('t', 'n', 2, ipt_hi-lat1+1, (jcap+2-l)/2,  &
#else
          call esmf_dgemm('t', 'n', 2, ipt_hi-lat1+1, (jcap+2-l)/2,  &
#endif
                          cons1, flnod(indod,1,nvar), len_trio_ls, plnod(indod,lat1), &
                          len_trio_ls, cons0, apod(1,lat1,nvar), 2 )
        enddo
!
!       compute the fourier coefficients for each level
!       -----------------------------------------------
!
        ilat_list(1) = 0
        do node = 1, npes - 1
          ilat_list(node+1) = ilat_list(node) + lats_nodes(node)
        end do
!$omp parallel do private(node,jj,ilat,lat,ipt_ls,nvar,kn)
        do node=1,npes
          do jj=1,lats_nodes(node)
            ilat  = ilat_list(node) + jj
            lat    = global_lats(ilat)
            ipt_ls = min(lat,latg-lat+1)
            if ( ipt_ls >= lat1s_a(ls_nodes(j,mype+1)) .and. lat_needed(lat) ) then
              kpts(node) = kpts(node) + 1
              kn = kpts(node)
!
              if ( lat <= latg2 ) then
!                                                northern hemisphere
                do nvar=1,nvars
                  works(1,nvar,kn,node) = apev(1,ipt_ls,nvar) + apod(1,ipt_ls,nvar)
                  works(2,nvar,kn,node) = apev(2,ipt_ls,nvar) + apod(2,ipt_ls,nvar)
                enddo
              else
!                                                southern hemisphere
                do nvar=1,nvars
                  works(1,nvar,kn,node) = apev(1,ipt_ls,nvar) - apod(1,ipt_ls,nvar)
                  works(2,nvar,kn,node) = apev(2,ipt_ls,nvar) - apod(2,ipt_ls,nvar)
                enddo
              endif
            endif
          enddo
        enddo
!
      enddo
!
      kptr = 0
      do node=1,npes
         do l=1,max_ls_nodes(node)
            lval = ls_nodes(l,node)+1
            do j=1,lats_node
               lat = global_lats(ipt_lats_node-1+j)
               if ( min(lat,latg-lat+1) >= lat1s_a(lval-1) .and. lat_needed(lat) ) then
                  kptr(node) = kptr(node) + 1
               endif
            enddo
         enddo
      enddo
!
!$omp parallel do private(node)
      do node=1,npes
         sendcounts(node) = kpts(node) * n2
         recvcounts(node) = kptr(node) * n2
         sdispls(node)    = (node-1)   * n2 * ls_dim * workdim
      end do
      work1dr(1:arrsz)=>workr
      work1ds(1:arrsz)=>works
      call mp_alltoall(work1ds, sendcounts, sdispls, &
                        work1dr,recvcounts,sdispls)
      nullify(work1dr)
      nullify(work1ds)
!$omp parallel do private(j,lat,lmax,nvar,lval,nv,n2)
      do j=1,lats_node
         lmax = min(jcap,lonf/2)
         n2   = lmax + lmax + 3
         if ( n2 <= lonf+2 ) then
            do nv=1,nvars
               do lval = n2, lonf+2
                  four_gr(lval,nv,j) = cons0
               enddo
            enddo
         endif
      enddo
!
      kptr = 0
!!
!$omp parallel do private(node,l,lval,j,lat,nvar,kn,n2)
      do node=1,npes
        do l=1,max_ls_nodes(node)
          lval = ls_nodes(l,node)+1
          n2   = lval + lval
          do j=1,lats_node
            lat = global_lats(ipt_lats_node-1+j)
            if ( min(lat,latg-lat+1) >= lat1s_a(lval-1) .and. lat_needed(lat) ) then
              kptr(node) = kptr(node) + 1
              kn = kptr(node)
              do nv=1,nvars
                four_gr(n2-1,nv,j) = workr(1,nv,kn,node)
                four_gr(n2,  nv,j) = workr(2,nv,kn,node)
              enddo
            endif
          enddo
        enddo
      enddo
!
      return
      end subroutine spec_to_four_mpas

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

 ! rows needed by any task; the others are not transformed
 allocate(lat_needed(latg))
 lat_needed = any(need_all == 1, dim=2)
 ipt_lo = latg2 + 1
 ipt_hi = 0
 do lat=1,latg
    if (lat_needed(lat)) then
       ipt_lo = min(ipt_lo, min(lat,latg-lat+1))
       ipt_hi = max(ipt_hi, min(lat,latg-lat+1))
    endif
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
!$omp parallel do private(i,rowmean)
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
