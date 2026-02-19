program slope_solver_omp
    use data_structure
    use io_module
    use calculation_module
    use slicing_module
    implicit none
    
    type(input_parameters_t) :: params
    real(DP) :: min_fos
    real(DP) :: crit_xc, crit_yc, crit_r
    real(DP) :: gamma_water 
    
    ! Initialized to avoid 'maybe uninitialized' warnings in OpenMP SHARED clause
    real(DP) :: dx = 0.0_DP, dy = 0.0_DP, dr = 0.0_DP
    
    integer :: log_unit, valid_circles_count, i
    character(len=20) :: method_str 
    
    ! Memory Buffer Variables
    integer :: total_circles, current_idx
    type(result_t), allocatable, dimension(:) :: buffer

    ! --- PARALLEL WORKSPACE VARIABLES ---
    ! These are marked as PRIVATE in the OMP directive
    real(DP) :: xc, yc, r, fos, fos_fellenius
    integer :: ix, iy, ir, err_code
    logical :: is_valid
    type(slice_t), allocatable, dimension(:) :: slices

    print *, "================================================="
    print *, "      SLOPE STABILITY SOLVER V1.8 - OPENMP       "
    print *, "      (Optimized Multi-Threaded Memory Buffer)   "
    print *, "================================================="

    call read_input_file("input.txt", params)
    
    ! --- DETERMINE UNIT WEIGHT OF WATER ---
    if (trim(adjustl(params%units)) == 'IMPERIAL') then
        gamma_water = 62.4_DP
        print *, "Units: IMPERIAL (Gamma_w = 62.4 pcf)"
    else
        gamma_water = 9.81_DP
        print *, "Units: METRIC (Gamma_w = 9.81 kN/m3)"
    end if
    
    ! Initialization of results
    min_fos = 999.0_DP
    crit_xc = 0.0_DP; crit_yc = 0.0_DP; crit_r = 0.0_DP
    valid_circles_count = 0
    method_str = trim(adjustl(params%solver_method))
    
    ! Calculate grid steps
    if (params%grid_steps_x > 0) dx = (params%grid_bottom_right(1) - params%grid_top_left(1)) / real(params%grid_steps_x, DP)
    if (params%grid_steps_y > 0) dy = (params%grid_bottom_right(2) - params%grid_top_left(2)) / real(params%grid_steps_y, DP)
    if (params%radius_steps > 0) dr = (params%radius_max - params%radius_min) / real(params%radius_steps, DP)

    ! --- PREPARE MEMORY BUFFER ---
    total_circles = (params%grid_steps_x + 1) * (params%grid_steps_y + 1) * (params%radius_steps + 1)
    allocate(buffer(total_circles))
    buffer%status = 1 ! Default to invalid
    
    print *, "Starting Search Grid..."
    print *, "Total Trial Circles: ", total_circles
    print *, "Solver Method:       ", method_str

    ! --- OPENMP PARALLEL SEARCH LOOP ---
    !$OMP PARALLEL &
    !$OMP PRIVATE(ix, iy, ir, xc, yc, r, slices, is_valid, fos_fellenius, fos, err_code, current_idx) &
    !$OMP SHARED(params, gamma_water, buffer, method_str, dx, dy, dr)
    
    ! Allocation of slices happens once per thread (High Efficiency)
    allocate(slices(params%num_slices))

    !$OMP DO REDUCTION(min: min_fos)
    do ix = 0, params%grid_steps_x
        do iy = 0, params%grid_steps_y
            do ir = 0, params%radius_steps
                
                ! Calculate unique thread-safe index for the buffer
                current_idx = ix * (params%grid_steps_y + 1) * (params%radius_steps + 1) + &
                              iy * (params%radius_steps + 1) + ir + 1
                
                xc = params%grid_top_left(1) + real(ix, DP) * dx
                yc = params%grid_top_left(2) + real(iy, DP) * dy
                r  = params%radius_min + real(ir, DP) * dr
                
                call create_slices_parallel(xc, yc, r, params%num_slices, &
                                   params%slope_surface_coords, &
                                   params%soils, &
                                   params%all_soil_boundaries, &
                                   params%water_table_coords, &
                                   gamma_water, & 
                                   params%surcharges, & 
                                   slices, is_valid, err_code)
                
                if (is_valid) then
                    ! Method Choice
                    fos_fellenius = calculate_fos_fellenius(slices, params%reinforcements, xc, yc, r)
                    if (trim(method_str) == 'BISHOP') then
                        fos = calculate_fos_bishop(slices, params%reinforcements, xc, yc, r, fos_fellenius)
                    else
                        fos = fos_fellenius
                    end if
                    
                    ! Store results to the buffer
                    buffer(current_idx)%xc  = xc
                    buffer(current_idx)%yc  = yc
                    buffer(current_idx)%r   = r
                    buffer(current_idx)%fos = fos
                    buffer(current_idx)%status = 0
                    
                    ! Update the global minimum
                    if (fos < min_fos) then
                        min_fos = fos
                        ! Use critical block only for shared coordinate updates
                        !$OMP CRITICAL
                        crit_xc = xc; crit_yc = yc; crit_r = r
                        !$OMP END CRITICAL
                    end if
                else
                    buffer(current_idx)%status = err_code + 1
                end if
                
            end do
        end do
    end do
    !$OMP END DO
    
    if (allocated(slices)) deallocate(slices)
    !$OMP END PARALLEL
    ! --- END OF PARALLEL REGION ---

    ! --- BATCH FILE OUTPUT (SERIAL) ---
    print *, "Search Complete. Writing Log File..."
    call open_log_file("log_results_omp.txt", log_unit)
    do i = 1, total_circles
        if (buffer(i)%status == 0) then
            valid_circles_count = valid_circles_count + 1
            call write_to_log(log_unit, buffer(i)%xc, buffer(i)%yc, buffer(i)%r, buffer(i)%fos, "OK")
        end if
    end do
    close(log_unit)

    print *, ""
    print *, "================================================="
    print *, "               SEARCH COMPLETED                  "
    print *, "================================================="
    print *, "Total Valid Circles: ", valid_circles_count
    print *, "Minimum FoS:         ", min_fos
    print *, "Critical Center Xc:  ", crit_xc
    print *, "Critical Center Yc:  ", crit_yc
    print *, "Critical Radius R:   ", crit_r
    print *, "================================================="

    call write_results_summary("results_omp.txt", min_fos, crit_xc, crit_yc, crit_r)
    
    if (allocated(buffer)) deallocate(buffer)

end program slope_solver_omp
