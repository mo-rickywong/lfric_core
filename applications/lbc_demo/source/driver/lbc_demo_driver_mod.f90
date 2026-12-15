!-----------------------------------------------------------------------------
! (C) Crown copyright 2025 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
!> Drives the execution of the lbc_demo application.
!>
!>
module lbc_demo_driver_mod

  use add_mesh_map_mod,         only: assign_mesh_maps
  use sci_checksum_alg_mod,     only: checksum_alg
  use clock_mod,                only: clock_type
  use config_mod,               only: config_type
  use constants_mod,            only: i_def, str_def, r_def
  use create_mesh_mod,          only: create_mesh, create_extrusion
  use driver_mesh_mod,          only: init_mesh
  use driver_modeldb_mod,       only: modeldb_type
  use driver_fem_mod,           only: init_fem, final_fem
  use driver_io_mod,            only: init_io, final_io
  use extrusion_mod,            only: extrusion_type,         &
                                      uniform_extrusion_type, &
                                      twod, prime_extrusion
  use field_collection_mod,     only: field_collection_type
  use field_mod,                only: field_type
  use apply_lbc_fields_alg_mod, only: apply_lbc_fields

  use inventory_by_mesh_mod,    only: inventory_by_mesh_type
  use lfric_xios_context_mod,   only: lfric_xios_context_type
  use log_mod,                  only: log_event,         &
                                      log_scratch_space, &
                                      log_level_info,    &
                                      log_level_error,   &
                                      log_level_trace
  use mesh_mod,                 only: mesh_type
  use mesh_collection_mod,      only: mesh_collection
  use write_field_set_mod,      only: write_field_set
  use xios,                     only: xios_set_domain_attr

  !------------------------------------
  ! Configuration modules
  !------------------------------------
  use base_mesh_config_mod, only: geometry_spherical, &
                                  geometry_planar,    &
                                  topology_non_periodic
  use lbc_demo_config_mod,  only: field_type_real

  implicit none

  private

  type(inventory_by_mesh_type) :: chi_inventory
  type(inventory_by_mesh_type) :: panel_id_inventory

  ! I/O context suffixes for diagnostic and LBC output
  character(*), parameter :: diag_context_suffix = ':diags'
  character(*), parameter :: lbc_context_suffix  = ':lbcs'

  public initialise, step, finalise

contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!> Sets up required state in preparation for run.
!> @param [in]     program_name An identifier given to the model being run
!> @param [in,out] modeldb      The structure that holds model state
subroutine initialise( program_name, modeldb)

  use init_lam_fields_alg_mod, only: init_lam_fields
  use init_lbc_fields_alg_mod, only: init_lbc_fields

  implicit none

  character(*),       intent(in)    :: program_name
  type(modeldb_type), intent(inout) :: modeldb

  type(mesh_type),  pointer :: mesh

  character(str_def), allocatable :: base_mesh_names(:)
  character(str_def), allocatable :: twod_names(:)

  class(extrusion_type),        allocatable :: extrusion
  type(uniform_extrusion_type), allocatable :: extrusion_2d

  character(str_def) :: prime_mesh_name
  character(str_def) :: lbc_mesh_name
  character(str_def) :: context_name

  integer(i_def) :: stencil_depth(1)
  integer(i_def) :: geometry
  integer(i_def) :: method
  integer(i_def) :: number_of_layers
  integer(i_def) :: tile_size_x
  integer(i_def) :: tile_size_y
  real(r_def)    :: domain_bottom
  real(r_def)    :: domain_height
  real(r_def)    :: scaled_radius

  logical :: check_partitions
  logical :: inner_halo_tiles
  logical :: prepartitioned

  logical :: write_diag

  logical :: enable_lbc
  logical :: apply_lbc
  logical :: write_lbc
  integer :: topology

  integer :: i

  integer(i_def), allocatable :: tile_size(:,:)
  integer(i_def), parameter :: one_layer = 1_i_def

  !=======================================================================
  ! Extract configuration variables
  !=======================================================================
  prime_mesh_name  = modeldb%config%base_mesh%prime_mesh_name()
  geometry         = modeldb%config%base_mesh%geometry()
  topology         = modeldb%config%base_mesh%topology()
  method           = modeldb%config%extrusion%method()
  domain_height    = modeldb%config%extrusion%domain_height()
  number_of_layers = modeldb%config%extrusion%number_of_layers()
  scaled_radius    = modeldb%config%planet%scaled_radius()
  prepartitioned   = modeldb%config%base_mesh%prepartitioned()

  if (prepartitioned) then
    tile_size_x = 1
    tile_size_y = 1
    inner_halo_tiles = .false.
  else
    tile_size_x = maxval([1,modeldb%config%partitioning%tile_size_x()])
    tile_size_y = maxval([1,modeldb%config%partitioning%tile_size_y()])
    inner_halo_tiles = modeldb%config%partitioning%inner_halo_tiles()
  end if

  write_diag = modeldb%config%io%write_diag()
  enable_lbc = modeldb%config%lbc_demo%enable_lbc()
  apply_lbc  = modeldb%config%lbc_demo%apply_lbc()
  write_lbc  = modeldb%config%lbc_demo%write_lbc()

  !=======================================================================
  ! Mesh setup
  !=======================================================================

  ! Two meshes required, the LAM and it's LBC counterpart. Construct
  ! the mesh names required.

  if (enable_lbc) then

    ! In order for LBC fields be enabled, the LBC mesh
    ! associated with the model LAM mesh must also
    ! be loaded from file.

    ! Perform check to see if the model mesh is suitable
    if (topology /= topology_non_periodic) then
      write(log_scratch_space,'(A)')                        &
          'Invalid configuration: Only non-periodic LAM '// &
          'domains currently suppported for LBC driving data.'
      call log_event(log_scratch_space, log_level_error)
    end if

    allocate(base_mesh_names(2))
    lbc_mesh_name = trim(prime_mesh_name)//'-lbc'
    base_mesh_names(2) = lbc_mesh_name

  else

    allocate(base_mesh_names(1))

  end if

  base_mesh_names(1) = prime_mesh_name

  !-------------------------------------------------------------------------
  ! Generate required extrusions
  ! Full depth and 2D extrusions of both are required test potential use cases.
  !-------------------------------------------------------------------------
  select case (geometry)

  case (geometry_planar)
    domain_bottom = 0.0_r_def

  case (geometry_spherical)
    domain_bottom = scaled_radius

  case default
    call log_event("Invalid geometry for mesh initialisation", &
                   log_level_error)
  end select

  allocate( extrusion, source=create_extrusion( method,           &
                                                domain_height,    &
                                                domain_bottom,    &
                                                number_of_layers, &
                                                prime_extrusion ) )

  extrusion_2d = uniform_extrusion_type( domain_bottom, &
                                         domain_bottom, &
                                         one_layer, twod )

  !-------------------------------------------------------------------------
  ! Initialise mesh objects and assign InterGrid maps
  !-------------------------------------------------------------------------
  stencil_depth = 1
  check_partitions = .false.
  allocate(tile_size(2,size(base_mesh_names)))
  tile_size(1,:) = tile_size_x
  tile_size(2,:) = tile_size_y

  call init_mesh( modeldb%config,              &
                  modeldb%mpi%get_comm_rank(), &
                  modeldb%mpi%get_comm_size(), &
                  base_mesh_names, extrusion,  &
                  inner_halo_tiles, tile_size, &
                  stencil_depth, check_partitions )

  allocate( twod_names, source=base_mesh_names )

  do i=1, size(twod_names)
    twod_names(i) = trim(twod_names(i))//'_2d'
  end do

  call create_mesh( base_mesh_names, extrusion_2d, &
                    inner_halo_tiles, tile_size,   &
                    alt_name=twod_names )
  call assign_mesh_maps( twod_names )


  !=======================================================================
  ! Build the FEM function spaces and coordinate fields
  !=======================================================================
  call init_fem( modeldb%config, chi_inventory, panel_id_inventory )

  !=======================================================================
  ! Setup general I/O system.
  !=======================================================================
  ! Set-up Diagnostics (LAM mesh) and LBCs (Rim-mesh) as separate I/O contexts
  ! allowing their output independent of each other.
  if (write_diag) then
    mesh => mesh_collection%get_mesh(prime_mesh_name)
    context_name = trim(program_name)//diag_context_suffix
    call init_output_context( trim(context_name), mesh, modeldb )
  end if

  if (enable_lbc .and. write_lbc) then
    mesh => mesh_collection%get_mesh(lbc_mesh_name)
    context_name = trim(program_name)//lbc_context_suffix
    call init_output_context( trim(context_name), mesh, modeldb )
  end if

  !=======================================================================
  ! Create and initialise prognostic fields
  !=======================================================================
  mesh => mesh_collection%get_mesh(prime_mesh_name)
  call init_lam_fields( mesh, modeldb )

  !=======================================================================
  ! Create and initialise LBC fields
  !=======================================================================
  if (enable_lbc .and. apply_lbc) then
    call init_lbc_fields( mesh, chi_inventory, modeldb )
  end if

  deallocate(base_mesh_names)

end subroutine initialise

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!> Performs a time step.
!> @param [in]     program_name An identifier given to the model being run
!> @param [in,out] modeldb      The structure that holds model state
subroutine step( program_name, modeldb )

  implicit none

  character(*),       intent(in)    :: program_name
  type(modeldb_type), intent(inout) :: modeldb

  logical :: use_xios_io
  logical :: write_diag
  logical :: enable_lbc, apply_lbc, write_lbc

  character(str_def) :: context_name

  use_xios_io = modeldb%config%io%use_xios_io()
  write_diag  = modeldb%config%io%write_diag()

  enable_lbc = modeldb%config%lbc_demo%enable_lbc()
  apply_lbc  = modeldb%config%lbc_demo%apply_lbc()
  write_lbc  = modeldb%config%lbc_demo%write_lbc()

  if (apply_lbc) then
    ! Update prognostic with LBC fields
    call apply_lbc_fields(modeldb)
  end if

  ! Output diagnostics/lbcs
  if (use_xios_io) then
    if (write_diag) then
      context_name = trim(program_name)//diag_context_suffix
      call write_output( modeldb, trim(context_name), 'depository' )
    end if

    if (enable_lbc .and. write_lbc) then
      context_name = trim(program_name)//lbc_context_suffix
      call write_output( modeldb, trim(context_name), 'lbc', &
                         id_suffix=lbc_context_suffix )
    end if
  end if

end subroutine step


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!> Tidies up after a run.
!> @param [in]     program_name An identifier given to the model being run
!> @param [in,out] modeldb      The structure that holds model state
subroutine finalise( program_name, modeldb )

  implicit none

  character(*),       intent(in)    :: program_name
  type(modeldb_type), intent(inout) :: modeldb

  type(field_collection_type), pointer :: depository

  integer(i_def) :: lbc_field_type

  lbc_field_type = modeldb%config%lbc_demo%field_type()

  !-------------------------------------------------------------------------
  ! Checksum output - Only for real fields
  !-------------------------------------------------------------------------
  if (lbc_field_type == field_type_real) then
    depository => modeldb%fields%get_field_collection('depository')
    call checksum_alg( program_name, field_collection=depository )
  end if

  call log_event( program_name//': model completed', log_level_trace )

  !-------------------------------------------------------------------------
  ! Driver layer finalise
  !-------------------------------------------------------------------------
  ! Finalise IO
  call final_io(modeldb)
  call final_fem()

end subroutine finalise

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!> @brief Initialises an output I/O context on the given mesh.
!> @param[in]     context_name  Unique I/O context identifier
!> @param[in]     mesh          Mesh used by the I/O context
!> @param[in,out] modeldb       Model state holding the I/O contexts
subroutine init_output_context( context_name, mesh, modeldb )

  implicit none

  character(*),       intent(in)    :: context_name
  type(mesh_type),    intent(in)    :: mesh
  type(modeldb_type), intent(inout) :: modeldb

  character(str_def) :: mesh_name

  mesh_name = mesh%get_mesh_name()

!  geometry  = mesh%geometry()
!  topology  = mesh%topology()

  write(log_scratch_space,'(A)')                     &
      'Setting up context ' // trim(context_name) // &
      ' for ' // trim(mesh_name)
  call log_event(log_scratch_space, log_level_info)

  call init_io(trim(context_name), trim(mesh_name), modeldb, &
               chi_inventory, panel_id_inventory, &
               mesh%geometry(), mesh%topology(),  & ! not used, remove in later pr
               before_close=set_ugrid_mesh_name)

end subroutine init_output_context

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!> @brief   Renames the current XIOS context's principle UGRID mesh.
!> @details Called before the XIOS context definition is closed. The node,
!!          edge and face domains of the principle mesh share the UGRID mesh
!!          name.
!!
!!          This allows fields on different meshes within an application
!!          (which should be unique) to be output via XIOS without clashing
!!          with each other.
!>--------------------------------------------------------------------------
!> @param[in] config  Application configuration object
!> @param[in] mesh    Mesh object
!> @param[in] clock   Model clock
subroutine set_ugrid_mesh_name(config, mesh, clock)

  implicit none

  type(config_type), intent(in) :: config
  type(mesh_type),   intent(in) :: mesh
  class(clock_type), intent(in) :: clock

  character(str_def) :: ugrid_name

  ugrid_name = mesh%get_mesh_name()

  call xios_set_domain_attr('node', name=trim(ugrid_name), dim_i_name=trim(ugrid_name))
  call xios_set_domain_attr('edge', name=trim(ugrid_name), dim_i_name=trim(ugrid_name))
  call xios_set_domain_attr('face', name=trim(ugrid_name), dim_i_name=trim(ugrid_name))

end subroutine set_ugrid_mesh_name

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!> @brief Writes a field collection through the named XIOS context.
!> @param[in,out] modeldb          Model state holding fields and I/O contexts
!> @param[in]     context_name     XIOS context to write the fields to
!> @param[in]     collection_name  Name of field collection to write
!> @param[in]     id_suffix        Optional: Suffix appended to field names to form
!!                                 XIOS field identifiers
subroutine write_output( modeldb, context_name, collection_name, id_suffix )

  implicit none

  type(modeldb_type), intent(inout) :: modeldb
  character(*),       intent(in)    :: context_name
  character(*),       intent(in)    :: collection_name

  character(*), optional, intent(in) :: id_suffix

  type(lfric_xios_context_type), pointer :: io_context
  type(field_collection_type),   pointer :: fld_collection

  character(str_def) :: suffix

  suffix = ''
  if (present(id_suffix)) suffix = trim(id_suffix)

  ! Field writes are sent to the current XIOS context
  call modeldb%io_contexts%get_io_context(context_name, io_context)
  call io_context%set_current()

  fld_collection => modeldb%fields%get_field_collection(collection_name)

  call write_field_set(fld_collection, suffix)

  nullify(io_context, fld_collection)

end subroutine write_output

end module lbc_demo_driver_mod
