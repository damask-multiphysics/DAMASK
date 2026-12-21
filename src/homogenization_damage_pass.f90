! SPDX-License-Identifier: AGPL-3.0-or-later
!--------------------------------------------------------------------------------------------------
!> @author Martin Diehl, KU Leuven
!> @brief Dummy homogenization scheme for 1 constituent per material point
!--------------------------------------------------------------------------------------------------
submodule(homogenization:damage) damage_pass

contains

module subroutine pass_init()

  integer :: &
    ho

  print'(/,1x,a)', '<<<+-  homogenization:damage:pass init  -+>>>'

  do ho = 1, size(material_name_homogenization)

    if (.not. damage_active(ho)) cycle

    print'(/,1x,a,1x,i0,a)', 'homogenization',ho,': '//material_name_homogenization(ho)

    if (homogenization_Nconstituents(ho) /= 1) &
      call IO_error(211,'(pass) with','N_constituents','!=1',emph=[2])
  end do

end subroutine pass_init

end submodule damage_pass
