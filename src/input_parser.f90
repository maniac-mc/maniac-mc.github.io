module input_parser

    use parameters
    use simulation_state
    use output_utils
    use check_utils
    use readers_utils
    use random_utils
    use, intrinsic :: iso_fortran_env, only: real64

    implicit none

contains

    !-----------------------------------------------------------------------------
    ! Reads the main MANIAC input file in two passes (prescan + actual read).
    !-----------------------------------------------------------------------------
    subroutine read_input_file()

        ! Allocate required arrays
        call allocate_atom_arrays()

        ! Parse input file and populate data
        call read_full_input_file(path%input)

        ! Validate and rescale move probabilities
        call rescale_move_probabilities()

        ! Print summary to log
        call print_input_summary()

    end subroutine read_input_file

    !---------------------------------------------------------------------------
    ! Opens the full MANIAC input file, reads and parses its contents by calling
    ! parse_input_file, then closes the file.
    !---------------------------------------------------------------------------
    subroutine read_full_input_file(filename)

        ! Input parameter
        character(len=*), intent(in) :: filename

        ! Local variables
        integer :: unit     ! Fortran unit number used to open the input file
        integer :: ios      ! I/O status returned by open/read operations

        open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
            call check_IO_status(filename, ios)
            call parse_input_file(unit)
        close(unit)

    end subroutine read_full_input_file

    !---------------------------------------------------------------------------
    ! Ensures the sum of move probabilities equals 1.0.
    ! If necessary, rescales all probabilities and warns the user.
    ! Aborts execution if probabilities are invalid.
    !---------------------------------------------------------------------------
    subroutine rescale_move_probabilities()

        real(real64) :: proba_total         ! Sum of all move probabilities (translation, rotation, etc.)
        real(real64) :: scale_factor        ! Factor used to rescale probabilities so they sum to 1.0

        ! Compute total probability
        proba_total = proba%translation + proba%rotation + proba%insertion_deletion + proba%swap + proba%widom

        ! Rescale if not exactly 1.0
        if (abs(proba_total - one) > tolerance) then

            scale_factor = one / proba_total
            proba%translation = proba%translation * scale_factor
            proba%rotation = proba%rotation * scale_factor
            proba%insertion_deletion = proba%insertion_deletion * scale_factor
            proba%swap = proba%swap * scale_factor
            proba%widom = proba%widom * scale_factor

            call warn_user("Move probabilities rescaled to sum to 1.0")

        end if

        ! Recompute total to validate
        proba_total = proba%translation + &
            proba%rotation + &
            proba%insertion_deletion + &
            proba%swap + &
            proba%widom

        ! Abort if proba invalid
        if (abs(proba_total - one) > tolerance) &
            call abort_run("Invalid move probabilities: must sum to 1.0", 1)

    end subroutine rescale_move_probabilities

    !-----------------------------------------------------------------------------
    ! Allocates all arrays for atoms, residues, molecules, and interaction parameters
    ! for both primary system and reservoir, based on system sizes and residue types.
    !-----------------------------------------------------------------------------
    subroutine allocate_atom_arrays()

        integer :: nb_type_res
        integer :: max_type_per_res

        nb_type_res = residue_info%number
        max_type_per_res = max_counts%types_per_residue

        ! Allocate per residue arrays
        allocate(residue_info%lambda(nb_type_res))
        allocate(residue_info%mass(nb_type_res))
        allocate(residue_info%names(nb_type_res))
        allocate(residue_info%atom(nb_type_res))
        allocate(residue_info%site_types(nb_type_res, max_type_per_res))
        allocate(residue_info%site_names(nb_type_res, max_type_per_res))

        ! Allocate atom arrays for primary and reservoir
        call allocate_coordinate(host, .true.)
        call allocate_coordinate(primary_guest, .false.)
        if (status%reservoir_provided) then
            call allocate_coordinate(reservoir_coord, .false.)
        end if
        allocate(residue_info%role(nb_type_res))

        call allocate_atom_block(primary)
        call allocate_atom_block(reservoir)

        allocate(connect%bonds(nb_type_res, NB_MAX_BOND, 3))
        allocate(connect%angles(nb_type_res, NB_MAX_ANGLE, 4))
        allocate(connect%dihedrals(nb_type_res, NB_MAX_DIHEDRAL, 5))
        allocate(connect%impropers(nb_type_res, NB_MAX_IMPROPER, 5))

        ! Allocate interaction parameters
        allocate(pair_coeff%sigma(nb_type_res, nb_type_res, &
                            max_counts%atoms_per_residue, max_counts%atoms_per_residue))
        allocate(pair_coeff%epsilon(nb_type_res, nb_type_res, &
                            max_counts%atoms_per_residue, max_counts%atoms_per_residue))

        ! Allocate input arrays
        allocate(thermo%fugacity(nb_type_res))
        allocate(thermo%chemical_potential(nb_type_res))
        allocate(thermo%is_active(nb_type_res))
        allocate(thermo%fugacity_set(nb_type_res))
        allocate(thermo%mu_set(nb_type_res))

        ! Allocate system bookkeeping arrays
        allocate(residue_info%types(nb_type_res))
        allocate(residue_info%bonds(nb_type_res))
        allocate(residue_info%angles(nb_type_res))
        allocate(residue_info%dihedrals(nb_type_res))
        allocate(residue_info%impropers(nb_type_res))
        allocate(residue_info%pattern_types(nb_type_res, max_counts%atoms_per_residue))

    end subroutine allocate_atom_arrays

    !-----------------------------------------------------------------------------
    ! Allocates all atom-level arrays for a given system, including charges, masses,
    ! types, IDs, molecular coordinates, and residue counters.
    ! This subroutine is used for both primary system and reservoir.
    !-----------------------------------------------------------------------------
    subroutine allocate_atom_block(system)

        type(type_box), intent(inout) :: system

        ! Allocate basic atom properties
        allocate(system%atoms%charges(residue_info%number, max_counts%atoms_per_residue))
        allocate(system%atoms%mass_by_site(residue_info%number, max_counts%atoms_per_residue))
        allocate(system%atoms%names(residue_info%number, max_counts%atoms_per_residue))
        allocate(system%atoms%types(residue_info%number, max_counts%atoms_per_residue))
        allocate(system%atoms%ids(residue_info%number, max_counts%atoms_per_residue))

        ! Allocate residue counters
        allocate(system%num%residues(residue_info%number))

    end subroutine allocate_atom_block

    !-----------------------------------------------------------------------------
    ! Allocate coordinate array for host, primary_guest, and reservoir
    !-----------------------------------------------------------------------------
    subroutine allocate_coordinate(type, is_host)

        ! Input parameters
        type(type_coordinate), intent(inout) :: type    ! host, primary_guest, reservoir
        logical :: is_host                              ! To differentiate host

        ! Local variables
        integer :: dim = 3                              ! Number of physical dimensions
        integer :: max_atom                             ! Maximum number of atom in the residue
        integer :: max_molecule                         ! Maximum number of molecule

        ! Detect max number of atom
        if (is_host) then
            ! Host (i.., the inactive residue)
            max_atom = max_counts%atoms_inactive_residue
            max_molecule = max_counts%inactive_residues
        else
            max_atom = max_counts%atoms_active_residue
            if (status%reservoir_provided) then
                ! In presence of a reservoir, the maximum number of molecule is
                ! the sum of residue in box and reservoir
                max_molecule = max_counts%active_residues
            else
                ! In absence of a reservoir, use NB_MAX_MOLECULE
                max_molecule = NB_MAX_MOLECULE
            end if
        end if

        ! Allocate molecular coordinates
        allocate(type%com(dim, residue_info%number, max_molecule))
        allocate(type%offset(dim, residue_info%number, max_molecule, max_atom))

    end subroutine allocate_coordinate

    !-----------------------------------------------------------------------------
    ! Reads the MANIAC input file, parses global parameters and residue blocks,
    ! validates required values, and initializes simulation probabilities and states.
    !-----------------------------------------------------------------------------
    subroutine parse_input_file(INFILE)

        ! Input parameter
        integer, intent(in) :: INFILE

        ! Local variables
        character(len=256) :: line           ! Current line read from input file
        character(len=256) :: rest_line      ! Portion of line after the keyword
        character(len=256) :: keyword        ! Keyword parsed from input line
        character(len=256) :: token          ! Token parsed from line (e.g., parameter name)
        character(len=100) :: val_cha        ! String value read from input (longer strings)
        character(len=10)  :: val_str        ! Short string value from input (e.g., site names)
        integer :: ios                       ! I/O status for read operations
        integer :: val_int                   ! Integer value read from input
        integer :: pos                       ! Position index within a string
        integer :: pos_val                   ! Start position of value in line after keyword
        integer :: n_ids                     ! Counter for number of IDs parsed (e.g., types/names)
        integer :: len_rest                  ! Length of rest_line
        integer :: new_pos                   ! Next token position in rest_line; guards against index() == 0 infinite loop
        real(real64) :: val_real             ! Real value read from input
        real(real64) :: proba_total          ! Sum of move probabilities for normalization
        logical :: in_residue_block          ! Flag indicating parsing inside a residue block
        logical :: val_bool                  ! Logical value read from input
        integer :: id_val                    ! Temporary integer for parsing site/type IDs
        logical :: has_nb_block, has_nb_step, has_temp, has_seed
        logical :: has_cutoff, has_tolerance
        logical :: has_translation_step, has_rotation_step, has_recalibrate
        logical :: has_histogram_every
        logical :: has_translation_proba, has_rotation_proba
        logical :: has_insertdel_proba, has_swap_proba, has_widom_proba
        logical :: has_fugacity, has_chemical_potential

        has_nb_block = .false.
        has_nb_step = .false.
        has_temp = .false.
        has_seed = .false.
        has_cutoff = .false.
        has_tolerance = .false.
        has_translation_step = .false.
        has_rotation_step = .false.
        has_recalibrate = .false.
        has_histogram_every = .false.
        has_translation_proba = .false.
        has_rotation_proba = .false.
        has_insertdel_proba = .false.
        has_swap_proba = .false.
        has_widom_proba = .false.

        ! Initialize state
        in_residue_block = .false.
        residue_info%number = 0

        ! Initialize all fugacities to -1.0 (indicating unset)
        thermo%fugacity(:) = -one
        ! Initialize all chemical_potential to 0.0 (indicating unset)
        thermo%chemical_potential(:) = zero
        ! No fugacity / chemical potential provided yet
        thermo%fugacity_set(:) = .false.
        thermo%mu_set(:) = .false.

        do
            read(INFILE, '(A)', IOSTAT=ios) line
            if (ios /= 0) exit
            if (line(1:1) == '#' .or. len_trim(line) == 0) cycle

            read(line, *) keyword
            pos_val = index(line, keyword) + len_trim(keyword) + 1
            if (pos_val > len(line)) then
                rest_line = ''
            else
                rest_line = adjustl(line(pos_val:))
            end if

            select case (trim(adjustl(keyword)))

            case ("nb_block")
                read(rest_line, *, iostat=ios) val_int
                if (ios /= 0) error stop "Error reading nb_block"
                status%desired_block = val_int
                has_nb_block = .true.

            case ("nb_step")
                read(rest_line, *, iostat=ios) val_int
                if (ios /= 0) error stop "Error reading nb_step"
                status%desired_step = val_int
                has_nb_step = .true.

            case ("temperature")
                read(rest_line, *, iostat=ios) val_real
                if (ios /= 0) error stop "Error reading temperature"
                if (val_real <= zero) error stop "Invalid temperature: must be > 0"
                thermo%temperature = val_real
                has_temp = .true.

            case ("seed")
                read(rest_line, *, iostat=ios) val_int
                if (ios /= 0) error stop "Error reading seed"
                mc_input%seed = val_int
                has_seed = .true.

            case ("ewald_tolerance")
                read(rest_line, *, iostat=ios) val_real
                if (ios /= 0) error stop "Error reading ewald_tolerance"
                if (val_real <= zero) error stop "Invalid ewald_tolerance: must be > 0"
                ewald%param%tolerance = val_real
                has_tolerance = .true.

            case ("real_space_cutoff")
                read(rest_line, *, iostat=ios) val_real
                if (ios /= 0) error stop "Error reading real_space_cutoff"
                if (val_real <= zero) error stop "Invalid real_space_cutoff: must be > 0"
                mc_input%real_space_cutoff = val_real
                has_cutoff = .true.

            case ("translation_step")
                read(rest_line, *, iostat=ios) val_real
                if (ios /= 0) error stop "Error reading translation_step"
                if (val_real <= zero) error stop "Invalid translation_step: must be > 0"
                mc_input%translation_step = val_real
                has_translation_step = .true.

            case ("rotation_step_angle")
                read(rest_line, *, iostat=ios) val_real
                if (ios /= 0) error stop "Error reading rotation_step_angle"
                if (val_real <= zero) error stop "Invalid rotation_step_angle: must be > 0"
                mc_input%rotation_step_angle = val_real
                has_rotation_step = .true.

            case ("recalibrate_moves")
                read(rest_line, *, iostat=ios) val_bool
                if (ios /= 0) error stop "Error reading recalibrate_moves"
                mc_input%recalibrate_moves = val_bool
                has_recalibrate = .true.

            case ("histogram_every")
                read(rest_line, *, iostat=ios) val_int
                if (ios /= 0) error stop "Error reading histogram_every"
                if (val_int < 1) error stop "Invalid histogram_every: must be >= 1"
                mc_input%histogram_every = val_int
                has_histogram_every = .true.

            case ("translation_proba")
                read(rest_line, *, iostat=ios) val_real
                if (ios /= 0) error stop "Error reading translation_proba"
                if (val_real < zero .or. val_real > one) error stop &
                    "Invalid translation_proba: must be in [0,1]"
                proba%translation = val_real
                has_translation_proba = .true.

            case ("rotation_proba")
                read(rest_line, *, iostat=ios) val_real
                if (ios /= 0) error stop "Error reading rotation_proba"
                if (val_real < zero .or. val_real > one) error stop &
                    "Invalid rotation_proba: must be in [0,1]"
                proba%rotation = val_real
                has_rotation_proba = .true.

            case ("insertion_deletion_proba")
                read(rest_line, *, iostat=ios) val_real
                if (ios /= 0) error stop "Error reading insertion_deletion_proba"
                if (val_real < zero .or. val_real > one) error stop &
                    "Invalid insertion_deletion_proba: must be in [0,1]"
                proba%insertion_deletion = val_real
                has_insertdel_proba = .true.

            case ("swap_proba")
                read(rest_line, *, iostat=ios) val_real
                if (ios /= 0) error stop "Error reading swap_proba"
                if (val_real < zero .or. val_real > one) error stop &
                    "Invalid swap_proba: must be in [0,1]"
                proba%swap = val_real
                has_swap_proba = .true.

            case ("widom_proba")
                read(rest_line, *, iostat=ios) val_real
                if (ios /= 0) error stop "Error reading widom_proba"
                if (val_real < zero .or. val_real > one) error stop &
                    "Invalid widom_proba: must be in [0,1]"
                proba%widom = val_real
                has_widom_proba = .true.

            case ("begin_residue")
                in_residue_block = .true.
                cycle

            case ("end_residue")
                in_residue_block = .false.
                residue_info%number = residue_info%number + 1
                cycle

            case default
                if (.not. in_residue_block) &
                    call abort_run("Unknown keyword in input: " // trim(keyword), 1)

            end select

            ! Residue parsing (types, names, fugacity, chemical potential nb-atoms)
            if (in_residue_block) then

                ! First, try to read the first two words from the line:
                ! 'token' will hold the keyword (e.g., 'name', 'state')
                ! 'val_cha' will hold the string value after the keyword
                read(line, *) token, val_cha

                ! Parse residue name or state
                if (trim(token) == "name") then

                    ! Store the residue name in the 1D array of residue names
                    residue_info%names(residue_info%number + 1) = trim(val_cha)

                ! Store the activity state of the residue: active (1) or inactive (0)
                else if (trim(token) == "state") then
                    select case (trim(val_cha))
                        case ("actif")
                            thermo%is_active(residue_info%number + 1) = .true.
                        case ("inactif")
                            thermo%is_active(residue_info%number + 1) = .false.
                        case default
                            call warn_user("Unknown state: " // trim(val_cha))
                            call abort_run("Unknown residue state")
                    end select
                end if

                ! Parse fugacity and number of atoms
                ! Adjust line for further parsing
                line = adjustl(trim(line))

                ! Split line into token and the rest of the line
                pos = index(line, ' ')
                if (pos > 0) then
                    token = line(1:pos-1)
                    rest_line = adjustl(line(pos+1:))
                else
                    token = trim(line)
                    rest_line = ''
                end if

                ! Check if the line specifies the fugacity
                if (trim(token) == 'fugacity') then
                    read(rest_line, *, iostat=ios) val_real
                    if (ios /= 0) call abort_run("Error reading fugacity")
                    thermo%fugacity(residue_info%number + 1) = val_real
                    thermo%fugacity_set(residue_info%number + 1) = .true.

                ! Check if the line specifies the chemical potential
                else if (trim(token) == 'chemical_potential') then
                    read(rest_line, *, iostat=ios) val_real
                    if (ios /= 0) call abort_run("Error reading chemical potential")
                    thermo%chemical_potential(residue_info%number + 1) = val_real
                    thermo%mu_set(residue_info%number + 1) = .true.

                ! Check if the line specifies the number of atoms
                else if (trim(token) == 'nb-atoms') then
                    read(rest_line, *, iostat=ios) val_int
                    residue_info%atom(residue_info%number + 1) = val_int
                end if
            end if

            ! Parse site types
            line = adjustl(trim(line))
            pos = index(line, ' ')
            if (pos > 0) then
                token = line(1:pos-1)
                rest_line = adjustl(line(pos+1:))
            else
                token = line
                rest_line = ''
            end if

            ! Parse the types of atoms for this residue
            if (trim(token) == 'types') then
                len_rest = len_trim(rest_line)
                pos = 1
                n_ids = 0
                do while (pos <= len_rest)
                    read(rest_line(pos:), *, iostat=ios) id_val
                    if (ios /= 0) exit
                    n_ids = n_ids + 1
                    residue_info%site_types(residue_info%number + 1, n_ids) = id_val
                    new_pos = pos + index(rest_line(pos:), ' ')
                    if (new_pos == pos .or. new_pos > len_rest + 1) exit
                    pos = new_pos
                end do
                residue_info%types(residue_info%number + 1) = n_ids

            ! Parse the names of atom types for this residue
            else if (trim(token) == 'names') then
                len_rest = len_trim(rest_line)
                pos = 1
                n_ids = 0
                do while (pos <= len_rest)
                    read(rest_line(pos:), *, iostat=ios) val_str
                    if (ios /= 0) exit
                    n_ids = n_ids + 1
                    residue_info%site_names(residue_info%number + 1, n_ids) = val_str
                    new_pos = pos + index(rest_line(pos:), ' ')
                    if (new_pos == pos .or. new_pos > len_rest + 1) exit
                    pos = new_pos
                end do
            end if

        end do

        ! Validate fugacity for active residues
        do val_int = 1, residue_info%number

            if (.not. thermo%is_active(val_int)) cycle

            has_fugacity = thermo%fugacity_set(val_int)
            has_chemical_potential = thermo%mu_set(val_int)

            ! Rule 1: at least one of fugacity / chemical_potential must be provided
            ! for every active residue when a move consumes the reservoir value
            ! (GCMC insertion/deletion AND identity swap both use 
            if (.not.(has_fugacity .or. has_chemical_potential) .and. &
                (proba%insertion_deletion > 0 .or. proba%swap > 0)) then
                call abort_run("Fugacity or chemical_potential missing for active residue: " // &
                            trim(residue_info%names(val_int)))
            end if

            ! Rule 2: cannot both be provided
            if (has_fugacity .and. has_chemical_potential) then
                call abort_run("Both fugacity and chemical potential were specified for active residue: " // &
                            trim(residue_info%names(val_int)))
            end if

            if (has_fugacity .and. thermo%fugacity(val_int) <= zero) then
                call abort_run("Invalid fugacity (must be > 0) for residue " // &
                            trim(residue_info%names(val_int)))
            end if

        end do

        ! === Validation of required parameters ===
        if (.not. has_nb_block)         error stop "Missing required parameter: nb_block"
        if (.not. has_nb_step)          error stop "Missing required parameter: nb_step"
        if (.not. has_temp)             error stop "Missing required parameter: temperature"
        if (.not. has_cutoff)           error stop "Missing required parameter: real_space_cutoff"
        if (.not. has_tolerance)        error stop "Missing required parameter: ewald_tolerance"
        if (.not. has_translation_step) error stop "Missing required parameter: translation_step"
        if (.not. has_rotation_step)    error stop "Missing required parameter: rotation_step_angle"

        ! Non mandatoray parameters
        if (.not. has_recalibrate) mc_input%recalibrate_moves = .false.
        ! Default: sample the histogram once per block. The max(...,1) guard is essential:
        ! nb_step can legitimately be 0 (e.g. energy test cases), and a zero sampling
        ! interval would cause an integer division by zero in the MC loop.
        if (.not. has_histogram_every) mc_input%histogram_every = max(status%desired_step, 1)
        ! === Ensure only enabled moves are counted ===
        if (.not. has_insertdel_proba) proba%insertion_deletion = zero
        if (.not. has_rotation_proba) proba%rotation = zero
        if (.not. has_translation_proba) proba%translation = zero
        if (.not. has_swap_proba) proba%swap = zero
        if (.not. has_widom_proba) proba%widom = zero

        ! === Sum of enabled probabilities ===
        proba_total = proba%translation + &
            proba%rotation + &
            proba%insertion_deletion + &
            proba%swap + &
            proba%widom

        ! === Check for impossible case ===
        if (proba_total < tolerance) then
            call abort_run("Invalid move probabilities: all enabled moves have zero probability", 1)
        end if

        if (proba%widom > 0 .and. proba%insertion_deletion > 0) then
            call abort_run("Cannot enable both Widom insertions and physical insertion/deletion moves", 1)
        end if

        ! Use provided seed, or generate a new one
        if (.not. has_seed .or. mc_input%seed == 0) then
            call system_clock(mc_input%seed)
        end if

        call seed_rng(mc_input%seed)
        call sort_residues()

    end subroutine parse_input_file

    !---------------------------------------------------------------------------
    ! This subroutine sorts all residue-related data structures in the simulatio
    ! according to the minimum atom type ID of each residue.
    !---------------------------------------------------------------------------
    subroutine sort_residues()

        integer :: i, j, k, n
        integer, allocatable :: keys(:), order(:)
        character(len=10), allocatable :: tmp_names_1d(:)
        integer, allocatable :: tmp_atom_in_residue(:), tmp_types_per_residue(:)
        logical, allocatable :: tmp_is_active(:), tmp_fugacity_set(:), tmp_mu_set(:)
        real(real64), allocatable :: tmp_fugacity(:), tmp_chemical_potential(:)
        integer, allocatable :: tmp_types_2d(:,:)
        character(len=10), allocatable :: tmp_names_2d(:,:)

        ! Number of residues
        n = residue_info%number

        ! Allocate temporary arrays
        allocate(keys(n), order(n))
        allocate(tmp_names_1d(n))
        allocate(tmp_is_active(n))
        allocate(tmp_fugacity_set(n))
        allocate(tmp_mu_set(n))
        allocate(tmp_fugacity(n))
        allocate(tmp_chemical_potential(n))
        allocate(tmp_atom_in_residue(n))
        allocate(tmp_types_per_residue(n))
        allocate(tmp_types_2d(size(residue_info%site_types,1), size(residue_info%site_types,2)))
        allocate(tmp_names_2d(size(residue_info%site_names,1), size(residue_info%site_names,2)))

        ! Compute sorting key for each residue: minimum atom type ID
        do i = 1, n
            keys(i) = minval(residue_info%site_types(i, 1:residue_info%types(i)))
        end do

        ! Initialize the order array to [1,2,3,...,n]
        order = [(i, i=1,n)]

        ! Simple insertion sort based on keys (min atom type)
        do i = 2, n
            k = order(i)
            j = i - 1
            do while (j >= 1 .and. keys(order(j)) > keys(k))
                order(j+1) = order(j)
                j = j - 1
            end do
            order(j+1) = k
        end do

        ! Reorder all residue arrays based on the computed order
        do i = 1, n
            k = order(i)
            tmp_names_1d(i) = residue_info%names(k)
            tmp_is_active(i) = thermo%is_active(k)
            tmp_fugacity_set(i) = thermo%fugacity_set(k)
            tmp_mu_set(i) = thermo%mu_set(k)
            tmp_fugacity(i) = thermo%fugacity(k)
            tmp_chemical_potential(i) = thermo%chemical_potential(k)
            tmp_atom_in_residue(i) = residue_info%atom(k)
            tmp_types_per_residue(i) = residue_info%types(k)
            tmp_types_2d(i,:) = residue_info%site_types(k,:)
            tmp_names_2d(i,:) = residue_info%site_names(k,:)
        end do

        ! Copy temporary arrays back into original arrays
        residue_info%names = tmp_names_1d
        thermo%is_active = tmp_is_active
        thermo%fugacity_set = tmp_fugacity_set
        thermo%mu_set = tmp_mu_set
        thermo%fugacity = tmp_fugacity
        thermo%chemical_potential = tmp_chemical_potential
        residue_info%atom = tmp_atom_in_residue
        residue_info%types  = tmp_types_per_residue
        residue_info%site_types = tmp_types_2d
        residue_info%site_names = tmp_names_2d

        ! Deallocate temporary arrays
        deallocate(keys, order, tmp_names_1d, tmp_is_active, tmp_fugacity_set, tmp_mu_set, &
                tmp_fugacity, tmp_chemical_potential, tmp_atom_in_residue, &
                tmp_types_per_residue, tmp_types_2d, tmp_names_2d)

    end subroutine sort_residues

end module input_parser
