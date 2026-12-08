!-----------------------------------------------------------------------------
! (c) Crown copyright Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
!> @brief   Create JEDI diagnostics.
!> @details Create JEDI diagnostic fields at time zero.
module create_jedi_diagnostic_fields_mod

  use constants_mod,                 only : i_def, l_def
  use log_mod,                       only : log_event,         &
                                            log_scratch_space, &
                                            LOG_LEVEL_INFO
  use field_parent_mod,              only : read_interface
  use field_collection_mod,          only : field_collection_type
  use fs_continuity_mod,             only : W3, Wtheta
  use mesh_mod,                      only : mesh_type
  use driver_modeldb_mod,            only : modeldb_type
  use lfric_xios_read_mod,           only : read_field_generic
  use init_time_axis_mod,            only : setup_field

  implicit none

  private

  public  :: create_jedi_diagnostic_fields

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

    type(field_collection_type), pointer             :: saved_diagnostic_fields
    logical(l_def)                                   :: checkpoint_restart_flag
    procedure(read_interface),   pointer             :: read_behaviour

    nullify( saved_diagnostic_fields, read_behaviour )

    call log_event( 'Create JEDI diagnostic fields', LOG_LEVEL_INFO )

    if (.not. modeldb%fields%field_collection_exists( "saved_diagnostics" )) then
      call modeldb%fields%add_empty_field_collection( "saved_diagnostics" )
    end if
    saved_diagnostic_fields => modeldb%fields%get_field_collection( "saved_diagnostics" )

    ! Read all necessary JEDI diagnostic fields from file.
    checkpoint_restart_flag = .false.
    read_behaviour => read_field_generic

    call setup_field( saved_diagnostic_fields, depository, prognostic_fields, &
        "turbulence__oblen", W3, mesh, checkpoint_restart_flag, &
        read_behaviour=read_behaviour, twod_mesh=twod_mesh, twod=.true. )

  end subroutine create_jedi_diagnostic_fields

end module create_jedi_diagnostic_fields_mod
