!-----------------------------------------------------------------------------
! (c) Crown copyright Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
!> @brief   Create IAU fields.
!> @details Create IAU field collection and add fields.
module create_jedi_diagnostic_fields_mod

  use constants_mod,                 only : i_def, l_def, str_def
  use log_mod,                       only : log_event,         &
                                            log_scratch_space, &
                                            LOG_LEVEL_INFO
  use field_mod,                     only : field_type
  use field_parent_mod,              only : read_interface
  use field_collection_mod,          only : field_collection_type
  use finite_element_config_mod,     only : element_order_h, element_order_v
  use function_space_collection_mod, only : function_space_collection
  use function_space_mod,            only : function_space_type
  use fs_continuity_mod,             only : W3, Wtheta
  use mesh_mod,                      only : mesh_type
  use driver_modeldb_mod,            only : modeldb_type
  use lfric_xios_read_mod,           only : read_field_generic
  use init_time_axis_mod,            only : setup_field

  implicit none

  private

  public  :: create_jedi_diagnostic_fields

  contains

  !> @brief   Create and add iau fields.
  !> @details Create IAU field collections to hold increments.
  !> @param[in]     mesh              The current 3d mesh identifier.
  !> @param[in]     twod_mesh         The current 2d mesh identifier
  !> @param[in,out] depository        Main collection of all fields in memory.
  !> @param[in,out] prognostic_fields The prognostic variables in the model.
  !> @param[in,out] modeldb           The model database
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
