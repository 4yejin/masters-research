! 1) Module-----------------------------------------------------------
module settings
      implicit none ! 오타방지
      integer, parameter :: dp = selected_real_kind(15,307)
        ! 소수점 15자리(최대 10^307)까지 정확히 계산

      !------------------------------
      real(dp), parameter :: RCUT_OO = 3.5_dp ! 산소산소거리(A)이내 - 변수(1)
      real(dp), parameter :: RCUT_OH = 2.45_dp 
        ! donor O(i)에서 선택된 H ... acceptor O(j) 사이 거리 cutoff
        ! 굳이 필요하지는 않음
      real(dp), parameter :: RCUT_TOPO = 1.3_dp
        ! H-O covalent bond = 0.95A, H(a)-H(b) hydrogen bond = 1.8~2A
        ! 두 값의 중간값 1.3A 사용
      real(dp), parameter :: COS_CUT = 0.866025403784_dp ! cos(30 deg)
        ! cos(30). 각도계산 최적화용, 180일때 수소결합 가장 강하나 여기까지 인정 - 변수(2)
      integer, parameter :: TYPE_H = 1 
      integer, parameter :: TYPE_O = 2 
      real(dp), parameter :: DT_PS = 0.005_dp
        ! time step : 0.5fs * 10step = 5fs = 0.005ps
      integer, parameter :: MAX_TAU = 8000 ! 그래프 그릴 최대 시간 frame
        ! 8000*0.005ps = 40ps 까지 확인
      character(len=100), parameter :: DUMP_FILE = 'dump_real' 
        ! dump파일 명에 맞추어 바꾸기
end module settings




! -----------------------------------------------------------------------
! 2) main program (call : 호출!)------------------------------------------
program hb_ACF
        use settings
        implicit none

        integer :: n_atoms, n_frames, n_waters
        real(dp) :: box_x, box_y, box_z ! box size
        real(dp) :: t1, t2 ! 시간 측정

        ! allocatable : 크기 나중에 정하는 동적 배열
        real(dp), allocatable :: pos(:,:,:) ! 좌표저장(시간, 원자, xyz)
        integer, allocatable :: atom_types(:) ! 원자 타입저장(H or O)
        integer, allocatable :: water_list(:,:) ! 물분자 가족 정의(부모 or 자식)
          ! (물분자번호, 1_O/2_H1/3_H2), 수소결합 판별 시 물분자 번호로 찾기 위해
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  
        integer(1), allocatable :: hb_map(:,:,:) ! 수소결합지도(0 or 1) !!!!
          ! 단순한 값이지만 개수가 많은 3차원 배열이므로, 메모리 4배 절약 가능 !!!!
          ! 40000 * 144 * 144 = 약 790만개, 1byte 정수 사용             !!!!
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  
        
        ! 결과 저장용
        real(dp) :: acf_i(0:MAX_TAU), acf_c(0:MAX_TAU)
          !intermittent & continuous 결과 값(ACF 평균값)
        integer :: t, i ! 반복문용 카운터
        
        call cpu_time(t1) ! 계산시작 시간 기록


        !!!!!! 2-1) file scan--------------------------------------------
        print *, "Scanning file: ", trim(DUMP_FILE)
          ! 서브루틴 호출 - 총 프레임 수, 원자 수, 박스 크기 읽기
        call get_trajectory_info(DUMP_FILE, n_frames, n_atoms, &
                box_x, box_y, box_z) ! 파일 전체를 훑음
        print *, "Info: ", n_frames, " frames,", n_atoms, " atoms."
        print *, "Box: ", box_x, box_y, box_z
        

        !!!!!! 2-2) memory 할당 & data load------------------------------
        allocate(pos(n_frames, n_atoms, 3)) ! 40000 * 432 * 3
        allocate(atom_types(n_atoms)) ! 432
          ! allocate : 크기를 먼저 알아야 메모리 할당 가능

        print *, "Loading trajectory..."
          ! 서브루틴 호출 - 실제 좌표를 읽어 RAM(pos 배열)에 저장
        call load_trajectory_data(DUMP_FILE, n_frames, n_atoms, pos, atom_types)
        print *, "Load complete."
          ! pos 데이터가 있어야 H-O 거리 계산해 h(t) 변수 0or1로 판별
          ! dump (=디스크) = 느림 --> pos 배열 (=RAM) = 빠름


        !!!!!! 2-3) H2O moleculer 정의-----------------------------------------
        print *, "Defining water molecules..."
        call define_water_topology(n_atoms, atom_types, pos(1,:,:), &
                box_x, box_y, box_z, water_list, n_waters) ! water_list 생성
        print *, "Found ", n_waters, " water molecules."
          ! pos(1,:,:) : 첫 프레임의 좌표 사용(물분자 공유결합(O-H)은 끊어지지 않으므로 한 번만 파악)


        !!!!!! 2-4) 수소결합 판별 - HB Mapping----------------------------------
        print *, "Mapping Hydrogen Bonds..."
        allocate(hb_map(n_frames, n_waters, n_waters))
          ! 물 분자 수(n_waters)에 맞추어 수소결합 판별 
        hb_map = 0_1 ! 0으로 초기화, 1 byte integer으로 -> 조건 맞을 때(결합 존재) 1로 바꿈

        !$OMP PARALLEL DO SCHEDULE(DYNAMIC)
           ! openMP 병렬화 가능한 코드!
        do t = 1, n_frames
          call map_hb(t, n_waters, water_list, pos(t,:,:), box_x, box_y, box_z, hb_map)
          if (mod(t, 500) == 0) write(*, '(A,I0,A)') "  Processed frame ", t, "..."
             ! 500 frames마다 진행상황 표시 (t번 프레임 * 40000 -> 총 80번 출력)
          call flush(6) ! 표준 출력장치 6번 강제로 비워서 버퍼 다 안차도 기록!
        end do
        !$OMP END PARALLEL DO


        !!!!!! 2-5) ACF calculation & save the result-------------------------
        print *, "Calculating ACF..."
        call calc_acf(n_frames, n_waters, MAX_TAU, hb_map, acf_i, acf_c)
           ! i : 재결합 허용 // c : 단절 허용 안함
        open(20, file='finaldata_acf_fortran', status='replace') ! 파일 있으면 덮어쓰기
        write(20, '(A)') "# Time(ps)  Intermittent  Continuous"
        do i = 0, MAX_TAU
          write(20, '(3F12.6)') real(i)*DT_PS, acf_i(i), acf_c(i)
             ! time, intermittent, continuous 값 순서대로 정렬
             ! 3F12 : 실수(float) 숫자 3개를 앞자리 만 ~ 소수점 이후 6자리까지
             ! real(i) : 정수 i -> 실수 i.0, DT_PS : 0.005ps(시간간격)
        end do
        close(20)
        print *, "Finished! Saved to finaldata_acf_fortran"

        call cpu_time(t2) ! 소요 시간 측정
        print *, "Total calcultion Time(sec):", t2 - t1

contains




! -----------------------------------------------------------------------
! 3) Subroutine---------------------------------------------------------- 
    ! 3-1) 파일 정보 스캔(몇 프레임?)------------------------------------
    subroutine get_trajectory_info(fname, nf, na, lx, ly, lz)
        character(len=*), intent(in) :: fname ! 입력 - 파일명
        integer, intent(out) :: nf, na ! 출력 - 프레임 수, 원자 수
        real(dp), intent(out) :: lx, ly, lz ! - 출력 - 박스 크기
        integer :: io, i
        character(len=200) :: line
        real(dp) :: lo, hi

        open(10, file=fname, status='old') ! 파일 없으면 에러
        nf = 0 ! 프레임 수 초기화

        ! 첫 헤더 읽기 - 원자수(na), 박스크기(lx, ly, lz) 확인
        do i=1,3; read(10,*) line; end do ! 첫 3줄은 건너뛰기
        read(10,*) na ! = 432
        read(10,*) line ! 'ITEM: ~' 줄 건너뛰기
        read(10,*) lo, hi; lx = hi-lo
        read(10,*) lo, hi; ly = hi-lo
        read(10,*) lo, hi; lz = hi-lo

        rewind(10) ! file을 맨처음으로 돌리기
        ! 프레임 수 세기
        do
            read(10, '(A)', iostat=io) line
            if (io /= 0) exit
               ! file 끝이면 탈출
            if (index(line, 'TIMESTEP') > 0) nf = nf + 1
               ! TIMESTEP 나올 때마다 프레임수(nf) 더하기 = 총 프레임수 계산
               ! -> 배열의 크기를 확정지어 메모리 동적 할당하기 위함
        end do
        close(10)
    end subroutine

    ! 3-2) load the data (read the x,y,z coordination)---------------------
    subroutine load_trajectory_data(fname, nf, na, r, types)
        character(len=*), intent(in) :: fname ! 파일명
        integer, intent(in) :: nf, na ! 프레임 수, 원자 수
        real(dp), intent(out) :: r(nf, na, 3) ! 좌표 저장 배열 (시간, 원자, xyz) = pos배열!
        integer, intent(out) :: types(na) ! 원자 타입 저장 배열 (H or O)

        integer :: i, t, id, typ
        real(dp) :: x, y, z
        character(len=200) :: dum

        open(10, file=fname, status='old')
        do t = 1, nf
            do i=1, 9; read(10,*) dum; end do ! Skip Header(9줄)
            do i = 1, na ! 원자 루프
                read(10,*) id, typ, x, y, z
                ! ID 정렬 가정 (input에 'dump_modify sort id' 필수!!! -프레임 별로 원자순서 뒤바뀔 수 있음)
                r(t, i, 1) = x
                r(t, i, 2) = y
                r(t, i, 3) = z
                if (t==1) types(i) = typ ! 첫 프레임에서만 원자타입(H인지 O인지) 저장
                ! typ : lammps에서 정의한 원자 타입 번호(H =1, O=2)
            end do
        end do
        close(10) ! 40000 프레임 * 432 원자 = 1728000 줄 읽음
    end subroutine

    ! 3-3) 물 분자 정의----------------------------------------------------------
    subroutine define_water_topology(na, types, r, lx, ly, lz, wlist, nw)
        integer, intent(in) :: na, types(na) ! 원자 수, 원자 타입 배열
        real(dp), intent(in) :: r(na, 3) ! 첫 프레임 좌표
        real(dp), intent(in) :: lx, ly, lz ! 박스 크기
        integer, allocatable, intent(out) :: wlist(:,:) ! 물분자 족보
        integer, intent(out) :: nw ! 물 분자 수

        integer :: i, j, h_cnt
        integer, allocatable :: tmp_list(:,:)
        real(dp) :: dx, dy, dz

        nw = count(types == TYPE_O) ! O 개수 = H2O 개수 = 144
        allocate(tmp_list(nw, 3)) ! 임시 배열
        tmp_list = 0 ! 0으로 초기화!

        nw = 0
        do i = 1, na
            if (types(i) == TYPE_O) then ! O 찾기
                nw = nw + 1
                tmp_list(nw, 1) = i ! O id 등록
                h_cnt = 0
                do j = 1, na
                    if (types(j) == TYPE_H) then ! O 찾았으니 H 찾기
                        dx = r(j,1)-r(i,1); dy = r(j,2)-r(i,2); dz = r(j,3)-r(i,3)
                           ! 좌표간 차이
                        call apply_mic(dx, dy, dz, lx, ly, lz) ! PBC 적용
                        if (dx**2+dy**2+dz**2 < RCUT_TOPO**2) then !거리의 제곱과 비교
                            h_cnt = h_cnt + 1 ! H 등록
                            if (h_cnt <= 2) then
                                tmp_list(nw, 1+h_cnt) = j
                            endif    
                        endif
                    endif  
                end do
                   ! 만약 O 하나당 H가 3개 이상 잡히는지 확인하기 위해 아래의 코드 추가
                if (h_cnt > 2) then
                    print *, "Warning: O atom", i, "has", h_cnt, "H atoms within 1.3 A"
                endif  
            endif
        end do
        allocate(wlist(nw, 3)) ! 물분자 족보 완성 : 144 산소 * 432 전체원자 훑음
        wlist = tmp_list
    end subroutine

    ! 3-4) HB 맵핑(H 결합 여부 파악)------------------------------------------
    ! t프레임에서 모든 물분자쌍(i,j)의 수소결합 여부를 판별해 hp_map에 0/1 저장 -> ACF의 핵심 변수 h(t,i j) 작성
    subroutine map_hb(t, nw, wlist, r, lx, ly, lz, map)
        integer, intent(in) :: t, nw, wlist(nw, 3) ! 프레임번호, 분자수, 족보
        real(dp), intent(in) :: r(:, :), lx, ly, lz ! 좌표, 박스 크기
        ! intent는 하나 뚫고 하나 고정 불가능- ex. r(:,3)
        integer(1), intent(inout) :: map(n_frames, nw, nw) ! 수소결합지도 : 이미 0으로 초기화 -> 1일때만 업뎃

        integer :: i, j
        integer :: h1_idx, h2_idx, h_idx ! donor O(i)에 붙은 'H1, H2, 선택된 H'의 원자번호

        real(dp) :: dx, dy, dz              ! O(i) -> O(j)
        real(dp) :: dx_H, dy_H, dz_H        ! O(i) -> Hi(selected)
        real(dp) :: dx1, dy1, dz1           ! Hi1 -> O(j)
        real(dp) :: dx2, dy2, dz2           ! Hi2 -> O(j)

        real(dp) :: r2_OO, r2_OH    ! |O_j - O_i|^2, |H_selected - O_i|^2
        real(dp) :: r2_H1Oj, r2_H2Oj, r2_HselOj ! |O_j - H_i1|^2, |O_j - H_i2|^2, 선택된 H와 O_j 사이 거리^2
        real(dp) :: cos_theta       !angle( O_i->O_j , O_i->H_selected )의 cosine

        do i = 1, nw ! 물분자 i : 수소결합 주는 쪽(donor)
            do j = 1, nw ! 물분자 j : 수소결합 받는 쪽(acceptor)
                if (i == j) cycle ! 자기자신과 결합 제외
                ! 144 *  144 (i==j 제외) : 20592쌍 검사 (map(t,i,j)과 map(t,j,i)는 다른 결합이므로 비대칭 행렬)

                map(t, i, j) = 0_1 
                ! 현재 프레임 t에서 donor i -> acceptor j 쌍은
                ! 일단 수소결합 없음(0)으로 두고, 아래 조건들을 모두 만족할 때만 1로 설정
                ! 이미 있어서 사실 없애도 무방

                ! 1. O(i) -> O(j) 변위벡터(dx, dy, dz)로 거리(=벡터의 크기,r_OO) 계산
                dx = r(wlist(j,1),1) - r(wlist(i,1),1)
                dy = r(wlist(j,1),2) - r(wlist(i,1),2)
                dz = r(wlist(j,1),3) - r(wlist(i,1),3)
                   ! wlist : N(물분자개수) X 3 행렬, 물분자별 H,O,O의 번호
                call apply_mic(dx, dy, dz, lx, ly, lz) 
                r2_OO = dx**2 + dy**2 + dz**2

                if (r2_OO >= RCUT_OO**2) cycle

                ! donor O(i)에 붙은 두 H
                h1_idx = wlist(i,2)
                h2_idx = wlist(i,3)

                if (h1_idx <= 0 .or. h2_idx <= 0) cycle

                ! 2) H1 ... O(j), H2 ... O(j) 거리 계산
                dx1 = r(wlist(j,1),1) - r(h1_idx,1)
                dy1 = r(wlist(j,1),2) - r(h1_idx,2)
                dz1 = r(wlist(j,1),3) - r(h1_idx,3)
                call apply_mic(dx1, dy1, dz1, lx, ly, lz)
                r2_H1Oj = dx1*dx1 + dy1*dy1 + dz1*dz1

                dx2 = r(wlist(j,1),1) - r(h2_idx,1)
                dy2 = r(wlist(j,1),2) - r(h2_idx,2)
                dz2 = r(wlist(j,1),3) - r(h2_idx,3)
                call apply_mic(dx2, dy2, dz2, lx, ly, lz)
                r2_H2Oj = dx2*dx2 + dy2*dy2 + dz2*dz2

                ! 3) O(j)에 더 가까운 H 하나만 선택
                if (r2_H1Oj <= r2_H2Oj) then
                    h_idx    = h1_idx
                    r2_HselOj = r2_H1Oj
                else
                    h_idx    = h2_idx
                    r2_HselOj = r2_H2Oj
                endif

                ! 4) 선택 사항: H ... O(j) 거리 cutoff
                if (r2_HselOj >= RCUT_OH**2) cycle

                ! 5) 선택된 H에 대해서만 O(i) -> H 벡터 계산
                dx_H = r(h_idx,1) - r(wlist(i,1),1)
                dy_H = r(h_idx,2) - r(wlist(i,1),2)
                dz_H = r(h_idx,3) - r(wlist(i,1),3)
                call apply_mic(dx_H, dy_H, dz_H, lx, ly, lz)

                r2_OH = dx_H*dx_H + dy_H*dy_H + dz_H*dz_H
                if (r2_OH <= 1.0e-12_dp) cycle

                ! 6) angle( O(i)->O(j), O(i)->H(selected) ) < 30 deg
                cos_theta = (dx*dx_H + dy*dy_H + dz*dz_H) / sqrt(r2_OO * r2_OH)

                if (cos_theta > COS_CUT) then
                    map(t, i, j) = 1_1
                endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            end do
        end do
    end subroutine

    ! 3-5) 서브루틴: ACF 계산-------------------------------------------------
    subroutine calc_acf(nf, nw, mtau, map, ri, rc)
    use omp_lib
    integer, intent(in) :: nf, nw, mtau
    integer(1), intent(in) :: map(nf, nw, nw)
    real(dp), intent(out) :: ri(0:mtau), rc(0:mtau)

    integer :: t0, tau, tau_max
    integer :: done_count, progress_now
    real(dp) :: wall_t0, elapsed
    real(dp) :: base_count

    real(dp), allocatable :: norm_all(:), ni_all(:), nc_all(:)
    real(dp), allocatable :: norm_loc(:), ni_loc(:), nc_loc(:)

    integer(1), allocatable :: hb0(:,:), alive(:,:)

    allocate(norm_all(0:mtau), ni_all(0:mtau), nc_all(0:mtau))
    norm_all = 0.0_dp
    ni_all   = 0.0_dp
    nc_all   = 0.0_dp

    done_count = 0
    wall_t0 = omp_get_wtime()

    !$OMP PARALLEL PRIVATE(t0, tau, tau_max, hb0, alive, norm_loc, ni_loc, nc_loc, &
    !$OMP& base_count, progress_now, elapsed) SHARED(done_count, wall_t0, norm_all, ni_all, nc_all)

        allocate(hb0(nw, nw), alive(nw, nw))
        allocate(norm_loc(0:mtau), ni_loc(0:mtau), nc_loc(0:mtau))

        norm_loc = 0.0_dp
        ni_loc   = 0.0_dp
        nc_loc   = 0.0_dp

        !$OMP DO SCHEDULE(DYNAMIC)
        do t0 = 1, nf
            tau_max = min(mtau, nf - t0)

            ! 시작시점 t0에서의 HB map
            hb0   = map(t0, 1:nw, 1:nw)
            alive = hb0

            base_count = real(count(hb0 /= 0_1), dp)

            do tau = 0, tau_max
                ! denominator: 시작시점 t0에서 결합 중인 쌍 수
                norm_loc(tau) = norm_loc(tau) + base_count

                if (tau == 0) then
                    ! tau=0에서는 intermittent, continuous 모두 시작시점과 동일
                    ni_loc(0) = ni_loc(0) + base_count
                    nc_loc(0) = nc_loc(0) + base_count
                else
                    ! intermittent: 시작시점과 t0+tau에서 모두 결합 중인가?
                    ni_loc(tau) = ni_loc(tau) + real( &
                        count((hb0 /= 0_1) .and. (map(t0+tau,1:nw,1:nw) /= 0_1)), dp)

                    ! continuous: 이전 tau까지 살아남은 쌍만 다음 frame과 AND
                    alive = alive * map(t0+tau,1:nw,1:nw)

                    nc_loc(tau) = nc_loc(tau) + real(count(alive /= 0_1), dp)
                endif
            end do

            !$OMP ATOMIC CAPTURE
            done_count = done_count + 1
            progress_now = done_count
            !$OMP END ATOMIC

            if (mod(progress_now, 1000) == 0 .or. progress_now == nf) then
                elapsed = omp_get_wtime() - wall_t0
                !$OMP CRITICAL
                write(*,'(A,I0,A,I0,A,F10.2,A)') &
                    "  ACF progress (t0): ", progress_now, "/", nf, &
                    ", elapsed = ", elapsed, " s"
                call flush(6)
                !$OMP END CRITICAL
            endif
        end do
        !$OMP END DO

        !$OMP CRITICAL
        norm_all = norm_all + norm_loc
        ni_all   = ni_all   + ni_loc
        nc_all   = nc_all   + nc_loc
        !$OMP END CRITICAL

        deallocate(hb0, alive, norm_loc, ni_loc, nc_loc)
    !$OMP END PARALLEL

    do tau = 0, mtau
        if (norm_all(tau) > 0.0_dp) then
            ri(tau) = ni_all(tau) / norm_all(tau)
            rc(tau) = nc_all(tau) / norm_all(tau)
        else
            ri(tau) = 0.0_dp
            rc(tau) = 0.0_dp
        endif
    end do

    deallocate(norm_all, ni_all, nc_all)
end subroutine

    ! 3-6) MIC, minimum lmage convention (why? PBC) ---------------------------
    subroutine apply_mic(dx, dy, dz, lx, ly, lz)
        real(dp), intent(inout) :: dx, dy, dz
        real(dp), intent(in) :: lx, ly, lz
        dx = dx - lx * nint(dx/lx)
        dy = dy - ly * nint(dy/ly)
        dz = dz - lz * nint(dz/lz)
        ! 거리가 box 길이 절반(L/2)보다 크면 반대쪽으로
        ! nint : 가까운 정수로 반올림. 0.3 = 0, 0.7 = 1, -0.3 = 0, -0.7 = -1
        !  
        ! (-) : 반대쪽에 더 가깝다.
    end subroutine

end program hb_ACF
