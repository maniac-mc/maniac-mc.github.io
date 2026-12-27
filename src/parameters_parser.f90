module parameters_parser

    use parameters
    use simulation_state
    use output_utils
    use check_utils
    use readers_utils
    use, intrinsic :: iso_fortran_env, only: real64

    implicit none

contains

    !---------------------------------------------------------------
    ! Reads Lennard-Jones parameters (epsilon, sigma) from input file,
    ! assigns them to atom type pairs in the system, and applies
    ! mixing rules (Lorentz-Berthelot) if needed.
    !---------------------------------------------------------------
    subroutine read_parameters()

        ! Local variables
        integer :: ios                                      ! I/O status code for file operations
        integer :: i, j, k, l                               ! Loop indices for iterating over residues and atoms
        integer :: pos_val                                  ! Position in the input line after the keyword for parsing
        integer :: val_int1, val_int2                       ! Temporary atom type indices read from pair_coeff line
        integer :: type_i, type_j                           ! Atom type indices for matching pair_coeff to residue/atom pairs
        real(real64) :: epsilon, sigma                      ! Lennard-Jones parameters: epsilon (kcal/mol, converted to Kelvin) and sigma (Å)
        integer :: INFILE = 3000                            ! File unit number for opening the parameter input file
        character(len=100) :: line                          ! Buffer to store each line read from the input file
        character(len=100) :: keyword                       ! Keyword extracted from the input line (e.g., "pair_coeff")
        character(len=100) :: rest_line                     ! Remaining part of the input line after the keyword
        logical, allocatable :: printed(:,:)                ! 2D array to track which atom type pairs have been logged
        integer, allocatable :: pair1(:), pair2(:)          ! Arrays to store first and second atom type indices of unique pairs
        real(real64), allocatable :: epsilons(:), sigmas(:) ! Arrays to store epsilon (kcal/mol) and sigma (Å) for unique pairs
        integer :: max_atom_type                            ! Maximum atom type index from atom_types array
        integer :: max_pairs                                ! Maximum possible number of unique atom type pairs
        integer :: n_pairs                                  ! Counter for the number of unique atom type pairs found
        logical, allocatable :: given(:,:)                  ! .true. if the pair is in the parameter file
        character(len=100) :: msg

        ! Determine the maximum atom type index for array allocation
        if (status%reservoir_provided) then
            max_atom_type = max(maxval(primary%atoms%types(:,:)), maxval(reservoir%atoms%types(:,:)) )
        else
            max_atom_type = maxval(primary%atoms%types(:,:))
        end if
        max_pairs = max_atom_type * max_atom_type           ! Calculate maximum possible pairs for array sizing

        allocate(printed(max_atom_type, max_atom_type))     ! Allocate array to track logged atom type pairs
        allocate(pair1(max_pairs), pair2(max_pairs))        ! Allocate arrays for storing atom type indices of pairs
        allocate(epsilons(max_pairs), sigmas(max_pairs))    ! Allocate arrays for storing epsilon and sigma values

        ! Initialise LJ coefficients to 0.0
        pair_coeff%sigma = 0.0_real64
        pair_coeff%epsilon = 0.0_real64

        printed = .false.                                   ! Initialize printed array to false (no pairs logged yet)

        allocate(given(max_atom_type, max_atom_type))       ! Allocate boolean array (2D)
        given = .false.                                     ! Initialise 'given' element to false
        val_int1 = 0
        val_int2 = 0

        open(UNIT=INFILE, FILE=path%parameters, STATUS='OLD', ACTION='read')

        do
            read(INFILE, '(A)', IOSTAT=ios) line
            if (ios /= 0) EXIT   ! End of file
            if (line(1:1) == '#' .OR. LEN_TRIM(line) == 0) cycle ! skip comments/blank lines

            read(line, *) keyword

            pos_val = INDEX(line, keyword) + LEN_TRIM(keyword) + 1 ! move past keyword + space
            if (pos_val > LEN(line)) then
                rest_line = ''
            else
                rest_line = ADJUSTL(line(pos_val:))
            end if

            select case (TRIM(ADJUSTL(keyword)))
                case ("pair_coeff")
                read(rest_line, *, IOSTAT=ios) val_int1, val_int2, epsilon, sigma
                if (ios /= 0) then
                    call abort_run("Failed to read pair_coeff value", 1)
                end if

            case ("mass", "bond_coeff", "angle_coeff", "dihedral_coeff", "improper_coeff")
                continue ! valid, but not used here

            case default
                call warn_user("Unknown keyword in parameter file: " // TRIM(keyword))
            end select

            do i = 1, residue_info%number
                do k = 1, residue_info%atom(i)
                    do j = 1, residue_info%number
                        do l = 1, residue_info%atom(j)
                            type_i = primary%atoms%types(i, k)
                            type_j = primary%atoms%types(j, l)
                            if ((type_i == val_int1) .and. (type_j == val_int2)) then
                                ! Record parameters
                                pair_coeff%sigma(i, j, k, l) = sigma
                                pair_coeff%epsilon(i, j, k, l) = epsilon

                                ! Also record the symmetric
                                pair_coeff%sigma(j, i, l, k) = sigma
                                pair_coeff%epsilon(j, i, l, k) = epsilon

                                ! In addition, in case of getting 0.0 0.0
                                given(type_i, type_j) = .true.
                                given(type_j, type_i) = .true.
                            end if
                        end do
                    end do
                end do
            end do
        end do

        close(INFILE)

        ! Every atom type needs its own pair_coeff line
        do i = 1, residue_info%number
            do k = 1, residue_info%atom(i)
                type_i = primary%atoms%types(i, k)
                if (.not. given(type_i, type_i)) then
                write(msg, '("Missing pair_coeff for atom type ",I0)') type_i
                call abort_run(TRIM(msg), 1)
                end if
            end do
        end do

        ! If cross parameters are missing, enforce Lorenz-Berthelot rule
        call apply_lorentz_berthelot(given)

        ! Print parameters in log
        call log_parameters(path%parameters, n_pairs, pair1, pair2, epsilons, sigmas)

    end subroutine read_parameters

    !---------------------------------------------------------------
    ! Fill missing cross pair_coeff via Lorentz-Berthelot mixing
    !---------------------------------------------------------------
    subroutine apply_lorentz_berthelot(given)

        logical, intent(in) :: given(:,:)   ! recorded before

        integer :: i, j, k, l               ! Loop indices for iterating over residues and atoms
        integer :: type_i, type_j           ! Atom type indices for the current pair of atoms
        real(real64) :: sigma, epsilon      ! Lennard-Jones parameters: sigma (Å) and epsilon (Kelvin) for the pair interaction
        character(len=200) :: formatted_msg ! String to hold formatted log messages for output
        logical, allocatable :: warned(:,:) ! 2D array to track if a warning has been logged for a pair of atom types
        integer :: max_atom_type            ! Maximum atom type index from atom_types_2d array

        ! Determine the maximum atom type index for array allocation
        if (status%reservoir_provided) then
            max_atom_type = max(maxval(primary%atoms%types(:,:)), maxval(reservoir%atoms%types(:,:)) )
        else
            max_atom_type = maxval(primary%atoms%types(:,:))
        end if
        allocate(warned(max_atom_type, max_atom_type))  ! Allocate warned array to track logged warnings for atom type pairs
        warned = .false.

        do i = 1, residue_info%number
            do k = 1, residue_info%atom(i)
                do j = 1, residue_info%number
                    do l = 1, residue_info%atom(j)

                        ! Detect direct coefficients
                        type_i = primary%atoms%types(i, k)
                        type_j = primary%atoms%types(j, l)

                        ! Mix only the pairs that are not in the parameter file
                        if (.not. given(type_i, type_j)) then

                            ! Apply Lorentz-Berthelot rule
                            sigma = (pair_coeff%sigma(i, i, k, k) + pair_coeff%sigma(j, j, l, l)) / 2
                            epsilon = sqrt(pair_coeff%epsilon(i, i, k, k) * pair_coeff%epsilon(j, j, l, l))

                            ! If direct coefficients are both positive, then record cross coefficients and print warning
                            if ((sigma > tolerance) .and. (epsilon > tolerance)) then
                                if (.not. warned(type_i, type_j) .and. .not. warned(type_j, type_i)) then

                                    ! Print the "rule enforcement" warning only once globally
                                    if (.not. any(warned)) then
                                        call info_message("Enforcing the Lorentz-Berthelot rule")
                                        call log_message("typei typej epsilon sigma")
                                    end if

                                    if (type_i < type_j) then
                                        write(formatted_msg,'("",I3," -",I3," : ",F8.4," Å ",F8.4," kcal/mol")') &
                                            type_i, type_j, sigma, epsilon
                                    else
                                        write(formatted_msg,'("",I3," -",I3," : ",F8.4," Å ",F8.4," kcal/mol")') &
                                            type_j, type_i, sigma, epsilon
                                    end if
                                    call log_message(formatted_msg)

                                    warned(type_i, type_j) = .true.
                                    warned(type_j, type_i) = .true.
                                end if

                                pair_coeff%sigma(i,j,k,l) = sigma
                                pair_coeff%epsilon(i,j,k,l) = epsilon

                            end if
                        end if
                    end do
                end do
            end do
        end do
    end subroutine apply_lorentz_berthelot

end module parameters_parser
