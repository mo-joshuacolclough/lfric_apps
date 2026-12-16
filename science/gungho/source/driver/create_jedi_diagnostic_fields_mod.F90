!-----------------------------------------------------------------------------
! (c) Crown copyright Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
!> @brief   Create JEDI diagnostics.
!> @details Create JEDI diagnostic fields at time zero.
module create_jedi_diagnostic_fields_mod

  use constants_mod,                 only : i_def, l_def, str_def
  use log_mod,                       only : log_event,         &
                                            log_scratch_space, &
                                            LOG_LEVEL_INFO,    &
                                            LOG_LEVEL_ERROR
  use field_mod,                     only : field_type
  use field_parent_mod,              only : field_parent_type, read_interface
  use field_collection_mod,          only : field_collection_type
  use field_collection_iterator_mod, only : field_collection_iterator_type
  use fs_continuity_mod,             only : W3, Wtheta
  use mesh_mod,                      only : mesh_type
  use driver_modeldb_mod,            only : modeldb_type
  use lfric_xios_read_mod,           only : read_state, read_field_generic
  use init_time_axis_mod,            only : setup_field
  use remove_field_collection_mod,   only : remove_field_collection

  implicit none

  private

  ! Prefix for read diagnostic fields.
  ! Used for a unique XIOS id for the field reads.
  character(len=*), parameter :: read_diag_prefix = "read_"

  public  :: create_jedi_diagnostic_fields
  public  :: read_jedi_diagnostic_fields

  contains

  !> @brief   Create and add JEDI diagnostic fields.
  !> @details Adds all possible JEDI diagnostic fields to be read at time zero.
  !>          This is done because diagnostic fields required by JEDI are not available in
  !>          the NL model at time zero in-memory, when running a second outer loop in the DA
  !>          process.
  !>          As a compromise it will need to be read in from a previous diagnostic file.
  !>          This is scientifically incorrect because the "current guess"/updated background
  !>          state will have updated fields at time zero applied by the IAU.
  !>          As soon as a model step is called then these fields will be updated with
  !>          the correct values at that time.
  !> @param[inout]  modeldb           The model database.
  !> @param[in]     mesh              The current 3d mesh identifier.
  !> @param[in]     twod_mesh         The current 2d mesh identifier
  !> @param[in,out] depository        Main collection of all fields in memory.
  !> @param[in,out] prognostic_fields The prognostic variables in the model.
  subroutine create_jedi_diagnostic_fields( modeldb, mesh, twod_mesh, &
                                            depository, prognostic_fields )

    implicit none

    type(modeldb_type),          intent(inout)       :: modeldb
    type(mesh_type),             intent(in), pointer :: mesh
    type(mesh_type),             intent(in), pointer :: twod_mesh
    type(field_collection_type), intent(inout)       :: depository
    type(field_collection_type), intent(inout)       :: prognostic_fields

    type(field_collection_type), pointer             :: read_diagnostic_fields
    logical(l_def)                                   :: checkpoint_restart_flag
    procedure(read_interface),   pointer             :: read_behaviour

    nullify( read_diagnostic_fields, read_behaviour )

    call log_event( 'Create JEDI diagnostic fields', LOG_LEVEL_INFO )

    if (.not. modeldb%fields%field_collection_exists( "read_diagnostics" )) then
      call modeldb%fields%add_empty_field_collection( "read_diagnostics" )
    end if
    read_diagnostic_fields => modeldb%fields%get_field_collection( "read_diagnostics" )

    ! Read all necessary JEDI diagnostic fields from file.
    checkpoint_restart_flag = .false.
    read_behaviour => read_field_generic

    call setup_field( read_diagnostic_fields, depository, prognostic_fields, &
        read_diag_prefix//"turbulence__oblen", W3, mesh, checkpoint_restart_flag, &
        read_behaviour=read_behaviour, twod_mesh=twod_mesh, twod=.true. )
    call setup_field( read_diagnostic_fields, depository, prognostic_fields, &
        read_diag_prefix//"surface__u10m", W3, mesh, checkpoint_restart_flag, &
        read_behaviour=read_behaviour, twod_mesh=twod_mesh, twod=.true. )
    call setup_field( read_diagnostic_fields, depository, prognostic_fields, &
        read_diag_prefix//"surface__v10m", W3, mesh, checkpoint_restart_flag, &
        read_behaviour=read_behaviour, twod_mesh=twod_mesh, twod=.true. )
    call setup_field( read_diagnostic_fields, depository, prognostic_fields, &
        read_diag_prefix//"surface__t1p5m", W3, mesh, checkpoint_restart_flag, &
        read_behaviour=read_behaviour, twod_mesh=twod_mesh, twod=.true. )
    call setup_field( read_diagnostic_fields, depository, prognostic_fields, &
        read_diag_prefix//"surface__rh1p5m", W3, mesh, checkpoint_restart_flag, &
        read_behaviour=read_behaviour, twod_mesh=twod_mesh, twod=.true. )
    call setup_field( read_diagnostic_fields, depository, prognostic_fields, &
        read_diag_prefix//"surface__grid_surface_temperature", W3, mesh, &
        checkpoint_restart_flag, read_behaviour=read_behaviour, &
        twod_mesh=twod_mesh, twod=.true. )
    call setup_field( read_diagnostic_fields, depository, prognostic_fields, &
        read_diag_prefix//"processed__pmsl", W3, mesh, checkpoint_restart_flag, &
        read_behaviour=read_behaviour, twod_mesh=twod_mesh, twod=.true. )

  end subroutine create_jedi_diagnostic_fields

  !> @brief   Read the JEDI diagnostic fields from file.
  !> @details Reads the fields held in the "read_diagnostics" collection, then
  !>          copies each into a field with the read prefix removed from its name
  !>          (e.g. "read_turbulence__oblen" -> "turbulence__oblen"), which is added
  !>          to the "saved_diagnostics" collection.
  !> @param[inout] modeldb  The model database.
  subroutine read_jedi_diagnostic_fields( modeldb )

    implicit none

    type( modeldb_type ), intent(inout) :: modeldb

    type(field_collection_type), pointer :: read_diagnostics
    type(field_collection_type), pointer :: saved_diagnostics
    type(field_collection_iterator_type) :: iterator
    class(field_parent_type),    pointer :: abstract_field_ptr
    type(field_type),            pointer :: read_field_ptr
    type(field_type)                     :: saved_field
    character(str_def)                   :: read_name

    nullify( read_diagnostics, saved_diagnostics, abstract_field_ptr, read_field_ptr )

    call log_event( 'JEDI DIAGNOSTICS: Read from diagnostic file.', LOG_LEVEL_INFO )
    read_diagnostics => modeldb%fields%get_field_collection("read_diagnostics")
    call read_state( read_diagnostics )

    if (.not. modeldb%fields%field_collection_exists( "saved_diagnostics" )) then
      call modeldb%fields%add_empty_field_collection( "saved_diagnostics" )
    end if
    saved_diagnostics => modeldb%fields%get_field_collection("saved_diagnostics")

    ! Fields cannot be renamed, so copy each read field (data included) into a
    ! new field named without the prefix.
    call iterator%initialise( read_diagnostics )
    do
      if ( .not. iterator%has_next() ) exit
      abstract_field_ptr => iterator%next()
      read_name = trim(adjustl( abstract_field_ptr%get_name() ))

      if ( read_name(1:len(read_diag_prefix)) /= read_diag_prefix ) then
        write( log_scratch_space, '(4A)' ) 'JEDI DIAGNOSTICS: field "', &
          trim(read_name), '" does not start with prefix ', read_diag_prefix
        call log_event( log_scratch_space, LOG_LEVEL_ERROR )
      end if

      select type( abstract_field_ptr )
      type is ( field_type )
        read_field_ptr => abstract_field_ptr
        call read_field_ptr%copy_field_serial( saved_field, &
                          name=trim(read_name(len(read_diag_prefix)+1:)) )
        call saved_diagnostics%add_field( saved_field )
      end select
    end do

    ! The prefixed read fields have been copied, so they are no longer needed
    call remove_field_collection( modeldb, "read_diagnostics" )

  end subroutine read_jedi_diagnostic_fields

end module create_jedi_diagnostic_fields_mod
