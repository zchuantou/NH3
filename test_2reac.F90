program test_2reac
  use ZDPlasKin

  implicit none

  double precision, parameter :: blzm_k = 1.380649d-23       ! J/K
  double precision, parameter :: q_element = 1.602176634d-19 ! C
  double precision, parameter :: feed_tolerance = 1.0d-12
  double precision, parameter :: tolerance = 1.0d-12

  ! ---------------------------------------------------------------------------
  ! 参数区：后续更换工况时，优先修改这一段
  ! 1. 气相进料组成：x_nh3 + x_h2 + x_n2 必须等于 1
  ! 2. x_fe 仅在当前机理包含 FE 位点/表面态时生效，不参与气相进料守恒
  ! 3. 论文主文默认工况：1 bar, 300 K, 98% N2 / 2% NH3, 3 kHz, 200 ns
  ! 4. 脉冲驱动量是功率密度三角波；E/N 由 p(t) 和 sigma 实时反算
  ! 5. 电子初值默认使用固定种子电子，保留旧的兼容初始化模式
  ! 6. 如果只是想改“论文工况”，通常只需要改这一段和下面的输出开关；
  !    不要优先去动主循环和 contains 里的辅助过程。
  ! ---------------------------------------------------------------------------

  ! NH3 裂解论文基准气相进料组成
  double precision, parameter :: x_nh3 = 0.02d0
  double precision, parameter :: x_h2  = 0.00d0
  double precision, parameter :: x_n2  = 0.98d0
  double precision, parameter :: x_fe  = 0.0d0

  ! 气体状态参数
  double precision, parameter :: pressure = 101325.0d0 ! Pa
  double precision, parameter :: gas_t = 373.15d0        ! K
  double precision, parameter :: n_gas = pressure / (blzm_k * gas_t) * 1.0d-6 ! cm-3

  ! 放电参数：
  ! 这里保留论文主文明确给出的时间框架默认值：
  ! 300 K, 1 bar, 98% N2 / 2% NH3, 3 kHz, 200 ns, 300 个脉冲
  ! 论文未直接给出脉冲功率密度峰值，因此默认用目标 E/N 峰值来反推功率密度峰值。
  ! reduced_field_peak_target = 100 Td 的选择仅用于把初始峰值 E/N 校准到论文报道范围
  ! (约 1-107 Td) 内，不是论文原文直接给出的输入参数。
  ! 若你后续主要是“换论文工况”，通常改 frequency / pulse_width / ipulses /
  ! reduced_field_peak_target；若主要是“调数值稳定性/速度”，通常改 dtime_on /
  ! dtime_off / atol_cfg / rtol_cfg / field_update_tol_td。
  double precision, parameter :: pulse_width = 200.0d-9
  double precision, parameter :: reduced_field_peak_target = 140.0d0
  double precision, parameter :: power_density_floor = 0.0d0 ! W/cm3
  ! 当前生成模块内部的 BOLSIG 最小场强是 0.1 Td，地板场不应低于这个值。
  ! readme.pdf 也说明 SOFT_RESET 不应被规律性地使用，因此这里采用稳定优先的 floor。
  double precision, parameter :: reduced_field_floor = 1.0d-0 ! Td
  integer,          parameter :: frequency = 3000
  integer,          parameter :: ipulses = 300
  double precision, parameter :: dtime_on = 1.0d-10
  double precision, parameter :: dtime_off = 1.0d-8
  double precision, parameter :: atol_cfg = 1.0d-6
  double precision, parameter :: rtol_cfg = 1.0d-2
  double precision, parameter :: sigma_floor = 1.0d-30
  double precision, parameter :: neutral_density_floor = 1.0d-30
  ! BOLSIG+ 在每个新 E/N 点都可能触发一次新的玻尔兹曼求解。
  ! 功率驱动下反算得到的 E/N 仍可能在每个时间步都略有变化。
  ! 这里保留 0.1 Td 更新阈值，把连续波形近似为足够细的阶梯波，
  ! 既保留脉冲轮廓，又显著减少对 BOLSIG+ DLL 的高频调用。
  double precision, parameter :: field_update_tol_td = 1.0d-1
  double precision, parameter :: epp = 0.4d0      ! 保留旧的兼容初始化量
  double precision, parameter :: p_deposition = epp * dble(frequency) * 2.0d3 ! 仅用于 init_from_power

  ! 电子初始密度模式：
  ! init_fixed 直接使用固定种子电子密度；
  ! init_from_power 保留旧代码中的兼容写法，默认不启用
  integer,          parameter :: init_fixed = 0
  integer,          parameter :: init_from_power = 1
  integer,          parameter :: electron_init_mode = init_fixed
  double precision, parameter :: ne_init_fixed = 1.0d13 ! cm-3

  ! 放电相位、三角波分段和输出文件单元号
  integer,          parameter :: state_discharge = 0
  integer,          parameter :: state_afterglow = 1
  integer,          parameter :: segment_rise = 0
  integer,          parameter :: segment_fall = 1
  integer,          parameter :: segment_afterglow = 2
  integer,          parameter :: unit_fraction = 1
  integer,          parameter :: unit_diag = 2
  integer,          parameter :: unit_final = 3
  integer,          parameter :: unit_pulse_debug = 4
  integer,          parameter :: n_optional_species = 7
  ! 这两个开关只控制主驱动自己的额外输出文件，不影响 QTPlasKin 的 qt_* 文件。
  ! qt_* 的写出频率在生成模块 zdplaskin_m.F90 里的 qtplaskin_rtol 控制。
  logical,          parameter :: enable_diag_output = .false.
  logical,          parameter :: enable_pulse_debug = .true.
  integer,          parameter :: debug_pulse_limit = 2
  double precision, parameter :: debug_tlocal_limit = 5.0d-8

  ! 物种索引、当前相位状态和可选输出标记
  integer :: i
  integer :: ie, in_atom, in2, in2a3, ih, ih2, inh, inh2, inh3
  integer :: ins, ihs, inhs, inh2s
  integer :: ife, infe, ihfe, inhfe, inh2fe
  integer :: optional_idx(n_optional_species)
  integer :: phase_code, segment_code, step_count
  integer :: last_applied_phase, last_applied_segment
  logical :: field_update_needed, trace_debug_step
  logical :: fe_species_enabled
  logical :: optional_present(n_optional_species)
  logical, allocatable :: is_gas_neutral(:)
  logical :: first_field_update

  ! 初始电子密度、关键组分初值、约化电场与功率驱动变量
  double precision :: density_ini_elec
  double precision :: nh3_init_density, h2_init_density
  double precision :: reduced_field_now
  double precision :: reduced_field_target, last_applied_field
  double precision :: power_density_peak, power_density_target

  ! 电子输运系数、实际电场和电子温度
  double precision :: mobility_n, mobility_n_now, mobility_si
  double precision :: electron_field_now, electron_temperature_now

  ! 功率沉积、累计能量、电导率和初始校准量
  double precision :: p_dtcj_old, p_dtcj_now, e_dtcj, ec, sigma_now, sigma0
  double precision :: sigma_for_field, last_valid_sigma
  double precision :: ne, ne0, gas_neutral_density_now, gas_neutral_density_0

  ! 时间推进变量和周期内局部时间
  double precision :: time, time_end, dtimeh
  double precision :: period, pulse_width_half
  double precision :: t_cycle_start, t_next_cycle, t_local, next_transition_local
  double precision :: pulse_time_ns

  ! 可选输出物种：如果机理中存在，就写入摘要文件。
  ! 想在 out_fraction.dat 里额外跟踪别的“非关键物种”，优先改这里。
  character(species_length), parameter :: optional_targets(n_optional_species) = (/ &
       'H2(v1) ', 'H2(v2) ', 'H2(v3) ', 'N2(v1) ', 'N2(v2) ', 'N2(v3) ', 'N2(V4) ' /)

  write(*, '(/,A)') 'TEST CASE'

  call validate_feed_definition()

  call ZDPlasKin_init()

  ! 初始化后先建立物种索引表，后续不再使用旧机理里的硬编码下标
  call ZDPlasKin_get_species_index('e', ie)
  call ZDPlasKin_get_species_index('N', in_atom)
  call ZDPlasKin_get_species_index('N2', in2)
  call ZDPlasKin_get_species_index('N2(A3)', in2a3)
  call ZDPlasKin_get_species_index('H', ih)
  call ZDPlasKin_get_species_index('H2', ih2)
  call ZDPlasKin_get_species_index('NH', inh)
  call ZDPlasKin_get_species_index('NH2', inh2)
  call ZDPlasKin_get_species_index('NH3', inh3)
  call require_species_index('N(S)', ins, 'surface proxy species')
  call require_species_index('H(S)', ihs, 'surface proxy species')
  call require_species_index('NH(S)', inhs, 'surface proxy species')
  call require_species_index('NH2(S)', inh2s, 'surface proxy species')
  call initialize_fe_species()
  write(*, '(A)') 'Surface proxy species (S) detected and tracked.'
  call initialize_optional_species()
  call build_gas_neutral_mask()

  density(:) = 0.0d0
  call ZDPlasKin_set_conditions(GAS_TEMPERATURE = gas_t, REDUCED_FREQUENCY = 0.0d0, REDUCED_FIELD = reduced_field_floor)

  ! 初始条件假设：
  ! 1. 气相初始包含论文基准进料 NH3/N2/H2
  ! 2. 表面代理物种 (S) 初值沿用 density(:)=0 的默认值
  ! 3. Fe 相关中间物种仅在机理包含对应物种时才初始化
  ! 4. (S) 与 FE/NFE/HFE/NHFE/NH2FE 都不并入 E/N 背景数密度
  call ZDPlasKin_set_density('NH3', x_nh3 * n_gas)
  call ZDPlasKin_set_density('H2', x_h2 * n_gas)
  call ZDPlasKin_set_density('N2', x_n2 * n_gas)
  if (fe_species_enabled) then
    call ZDPlasKin_set_density('FE', x_fe * n_gas)
    call ZDPlasKin_set_density('NFE', 0.0d0)
    call ZDPlasKin_set_density('HFE', 0.0d0)
    call ZDPlasKin_set_density('NHFE', 0.0d0)
    call ZDPlasKin_set_density('NH2FE', 0.0d0)
  end if

  nh3_init_density = x_nh3 * n_gas
  h2_init_density = x_h2 * n_gas
  gas_neutral_density_now = get_gas_neutral_density()
  gas_neutral_density_0 = gas_neutral_density_now

  ! 保留全程 QTPlasKin 输出；实际写出频率由生成模块中的 QT 阈值控制。
  ! 想保留 qt_* 文件但缩小文件体积，优先改 zdplaskin_m.F90 里的 qtplaskin_rtol。
  call ZDPlasKin_set_config(ATOL = atol_cfg, RTOL = rtol_cfg, QTPLASKIN_SAVE = .true.)
  allocate(qtplaskin_user_data(4), qtplaskin_user_names(4))
  ! 向 QTplaskin 额外写入几个用户诊断量：相位、累计能量、实际电场、输入功率密度
  qtplaskin_user_names(1) = 'phase'
  qtplaskin_user_names(2) = 'EC_mJcm3'
  qtplaskin_user_names(3) = 'E_Vpm'
  qtplaskin_user_names(4) = 'Pin_Wcm3'
  qtplaskin_user_data(:) = 0.0d0

  select case (electron_init_mode)
  case (init_fixed)
    density_ini_elec = ne_init_fixed
  case (init_from_power)
    ! 保留旧代码中的功率反推初始化，仅作兼容用途。
    ! 当前正式算例默认使用固定种子电子。
    call ZDPlasKin_set_conditions(REDUCED_FREQUENCY = 0.0d0, REDUCED_FIELD = reduced_field_peak_target)
    call ZDPlasKin_get_conditions(ELEC_MOBILITY_N = mobility_n)

    ! 迁移率单位沿用旧代码换算，但 N 只取气相中性总数密度。
    ! 根据 ZDPlasKin 文档，ELEC_MOBILITY_N 的单位为 cm^-1 V^-1 s^-1。
    mobility_si = get_mobility_si(mobility_n, gas_neutral_density_now)

    if (.not. (mobility_si > 0.0d0)) then
      write(*, '(A)') 'ERROR: invalid ELEC_MOBILITY_N while initializing electrons from power.'
      stop 1
    end if
    electron_field_now = reduced_field_peak_target * gas_neutral_density_now * 1.0d6 * 1.0d-21
    density_ini_elec = p_deposition / (q_element * mobility_si * electron_field_now**2) * 1.0d-6
    if (.not. (density_ini_elec > 0.0d0)) then
      write(*, '(A)') 'ERROR: initial electron density from power is non-positive or undefined.'
      stop 1
    end if
  case default
    write(*, '(A,I3)') 'ERROR: unsupported electron_init_mode = ', electron_init_mode
    stop 1
  end select

  call ZDPlasKin_set_density('e', density_ini_elec)
  ne0 = density_ini_elec
  gas_neutral_density_0 = get_gas_neutral_density()
  call calibrate_power_density_peak(gas_neutral_density_0, ne0, sigma0, power_density_peak)
  call ZDPlasKin_set_conditions(REDUCED_FIELD = reduced_field_floor)
  mobility_n_now = mobility_n

  ! 输出文件：
  ! out_fraction.dat  每个脉冲结束时的摘要量
  ! out_yanzheng.dat  时间推进过程中的诊断量
  ! out_final.dat     算例结束时的全物种密度
  ! out_pulse_debug.dat 脉冲边界/场更新/时间推进的定点诊断
  open(unit = unit_fraction, file = 'out_fraction.dat', status = 'replace')
  open(unit = unit_final, file = 'out_final.dat', status = 'replace')
  if (enable_diag_output) open(unit = unit_diag, file = 'out_yanzheng.dat', status = 'replace')
  if (enable_pulse_debug) open(unit = unit_pulse_debug, file = 'out_pulse_debug.dat', status = 'replace')

  call write_fraction_header(unit_fraction)
  call write_final_header(unit_final)
  if (enable_diag_output) call write_diag_header(unit_diag)
  if (enable_pulse_debug) call write_pulse_debug_header(unit_pulse_debug)

  ! 打印本次算例的关键初始量，便于先核对工况和初始状态是否正确
  write(*, '(A,1PE12.4)') 'N_gas [cm-3] = ', n_gas
  write(*, '(A,1PE12.4)') 'N_neutral,0 [cm-3] = ', gas_neutral_density_0
  write(*, '(A,1PE12.4)') 'ne_init [cm-3] = ', density_ini_elec
  write(*, '(A,1PE12.4)') 'E/N peak target [Td] = ', reduced_field_peak_target
  write(*, '(A,1PE12.4)') 'sigma0 [S/m] = ', sigma0
  write(*, '(A,1PE12.4)') 'Power density peak [W/cm3] = ', power_density_peak

  ! 主循环前的状态初始化：
  ! 这一段负责把“积分器状态”和“驱动状态”同时归零。
  ! 如果后续想把仿真改成从非零时间或非零场启动，需要从这里一起改。
  p_dtcj_old = 0.0d0
  p_dtcj_now = 0.0d0
  ec = 0.0d0
  step_count = 0
  time = 0.0d0
  reduced_field_now = reduced_field_floor
  electron_field_now = reduced_field_floor * gas_neutral_density_0 * 1.0d6 * 1.0d-21
  electron_temperature_now = 0.0d0
  last_valid_sigma = sigma0
  period = 1.0d0 / dble(frequency)
  pulse_width_half = 0.5d0 * pulse_width
  t_cycle_start = 0.0d0
  t_next_cycle = period
  first_field_update = .true.
  last_applied_field = -1.0d0
  last_applied_phase = -1
  last_applied_segment = -1

  ! =========================
  ! 主时间推进循环
  ! =========================
  ! 外层 do i = 1, ipulses 管脉冲编号；
  ! 内层 do while(...) 管单个脉冲周期内的积分推进。
  ! 若你后续想：
  ! - 改总脉冲数：改 ipulses
  ! - 改周期内相位划分：改 get_waveform_state()
  ! - 改积分步长策略：改 get_step_size()
  ! - 改 E/N 反推规则：改这里和 build_gas_neutral_mask()
  do i = 1, ipulses
    time_end = t_next_cycle
    ec = 0.0d0
    p_dtcj_old = 0.0d0
    p_dtcj_now = 0.0d0

    do while (time < time_end - tolerance)
      ! 先根据当前周期内时间，判断当前处在三角脉冲的哪一段，
      ! 并得到“输入功率密度”而不是“诊断功率密度”。
      t_local = max(time - t_cycle_start, 0.0d0)
      call get_waveform_state(t_local, phase_code, segment_code, power_density_target, next_transition_local)

      ! 按当前相位和下一个分段切换位置选择时间步
      dtimeh = get_step_size(phase_code, t_local, next_transition_local, time_end - time)
      if (dtimeh <= 0.0d0) exit

      ! 用当前等离子体状态估算 sigma，再按论文公式由 p(t) 反算 E/N。
      ! 这里的 sigma 是“状态量”，power_density_target 才是“驱动量”；
      ! 后续若要保持和论文放电公式一致，应优先改输入功率或背景数密度定义，
      ! 不要把 sigma 直接写成经验常数。
      gas_neutral_density_now = get_gas_neutral_density()
      call ZDPlasKin_get_density('e', ne)

      ! 避免在每个时间步额外调用 ZDPlasKin_get_conditions，
      ! 直接复用上一步求解后缓存下来的电子迁移率，减少对 BOLSIG DLL 的高频触发。
      if (step_count == 0) then
        mobility_n_now = mobility_n
      else
        mobility_n_now = ZDPlasKin_cfg(5)
      end if

      mobility_si = get_mobility_si(mobility_n_now, gas_neutral_density_now)
      if (.not. (mobility_si >= 0.0d0)) mobility_si = 0.0d0
      sigma_now = q_element * (ne * 1.0d6) * mobility_si
      if (.not. (sigma_now >= 0.0d0)) sigma_now = 0.0d0
        ! 只在放电期更新“最近一次有效电导率”。
        ! 如果在长余晖中继续更新，last_valid_sigma 会被电子密度衰减到接近 0 的值污染，
        ! 导致下一脉冲刚起步时按 p = sigma * E^2 反算出异常巨大的 E/N。
        if (phase_code == state_discharge .and. power_density_target > power_density_floor .and. &
            sigma_now > sigma_floor) last_valid_sigma = sigma_now

      ! afterglow 的输入功率密度默认为 0；若数值上不能直接用 0 Td，
      ! 则只对“施加给求解器的场”使用 reduced_field_floor。
      ! 这个 floor 是数值保护，不是论文输入参数。
        sigma_for_field = sigma_now
        if (sigma_for_field <= sigma_floor) sigma_for_field = max(last_valid_sigma, sigma0)

      ! 余晖末端和下一脉冲起点都可能处在极低场，导致当前步读取到的 sigma_now 无效。
      ! 这时用上一轮有效电导率作为重燃预测值，避免把后续脉冲永久锁死在 E/N floor。
      if (power_density_target <= power_density_floor .or. sigma_for_field <= sigma_floor .or. &
          gas_neutral_density_now <= neutral_density_floor) then
        reduced_field_target = reduced_field_floor
        else
          electron_field_now = sqrt((power_density_target * 1.0d6) / sigma_for_field)
          reduced_field_target = electron_field_now / (gas_neutral_density_now * 1.0d6) / 1.0d-21
          if (.not. (reduced_field_target > 0.0d0)) reduced_field_target = reduced_field_floor
          ! 当前功率峰值本来就是由 reduced_field_peak_target 校准得到的。
          ! 若在低导电率极限下反算得到更高的 E/N，则说明已经超出该校准适用域；
          ! 这里把 E/N 限制在目标峰值内，避免把 BOLSIG 推到非物理/不稳定区间。
          reduced_field_target = min(reduced_field_target, reduced_field_peak_target)
        end if

        field_update_needed = should_update_reduced_field(reduced_field_target, phase_code, segment_code)
        trace_debug_step = should_trace_debug(i, t_local) .or. field_update_needed

        if (enable_pulse_debug .and. trace_debug_step) then
          call write_pulse_debug_row(unit_pulse_debug, 'PRE_SET', i, step_count, time, t_local, phase_code, &
               segment_code, power_density_target, ne, gas_neutral_density_now, mobility_n_now, sigma_now, &
               sigma_for_field, last_valid_sigma, reduced_field_target, last_applied_field, ZDPlasKin_cfg(3), dtimeh, &
               field_update_needed)
        end if

        if (field_update_needed) then
          reduced_field_now = reduced_field_target
          call apply_reduced_field_condition(reduced_field_now, phase_code, segment_code)
        else
          reduced_field_now = last_applied_field
        end if

        if (enable_pulse_debug .and. trace_debug_step) then
          call write_pulse_debug_row(unit_pulse_debug, 'POST_SET', i, step_count, time, t_local, phase_code, &
               segment_code, power_density_target, ne, gas_neutral_density_now, mobility_n_now, sigma_now, &
               sigma_for_field, last_valid_sigma, reduced_field_now, last_applied_field, ZDPlasKin_cfg(3), dtimeh, &
               field_update_needed)
        end if

        ! 诊断电场和诊断功率基于“最终施加给求解器的 E/N”计算。
        ! 所以这里写出的 Pin 和后面累计的 EC 可以用来检查驱动是否按预期工作。
        electron_field_now = reduced_field_now * gas_neutral_density_now * 1.0d6 * 1.0d-21
        p_dtcj_now = sigma_now * electron_field_now**2 * 1.0d-6

      ! 把当前相位、累计能量、电场和输入功率密度传给 QTPlasKin 输出
      qtplaskin_user_data(1) = dble(phase_code)
        qtplaskin_user_data(2) = ec
        qtplaskin_user_data(3) = electron_field_now
        qtplaskin_user_data(4) = power_density_target

        if (enable_pulse_debug .and. trace_debug_step) then
          call write_pulse_debug_row(unit_pulse_debug, 'PRE_TSTEP', i, step_count, time, t_local, phase_code, &
               segment_code, power_density_target, ne, gas_neutral_density_now, mobility_n_now, sigma_now, &
               sigma_for_field, last_valid_sigma, reduced_field_now, last_applied_field, ZDPlasKin_cfg(3), dtimeh, &
               field_update_needed)
        end if

        ! 推进一个时间步，时间由主程序显式累加
        call ZDPlasKin_timestep(time, dtimeh)
        time = time + dtimeh

      ! 功率密度公式对应论文式 (2)：dP/dV = J*E = sigma*E^2。
      ! 这里的 p_dtcj_now 是由当前状态和实际施加场反算得到的诊断量，不是脉冲驱动输入。
      e_dtcj = (p_dtcj_old + p_dtcj_now) * dtimeh * 0.5d0 * 1.0d3
      ec = ec + e_dtcj
      p_dtcj_old = p_dtcj_now

      ! 直接复用当前时间步后的电子温度，避免为了打印再额外查询一次输运量
      electron_temperature_now = ZDPlasKin_cfg(4)
      qtplaskin_user_data(1) = dble(phase_code)
        qtplaskin_user_data(2) = ec
        qtplaskin_user_data(3) = electron_field_now
        qtplaskin_user_data(4) = power_density_target

        if (enable_pulse_debug .and. trace_debug_step) then
          call write_pulse_debug_row(unit_pulse_debug, 'POST_TSTEP', i, step_count, time, t_local, phase_code, &
               segment_code, power_density_target, ne, gas_neutral_density_now, mobility_n_now, sigma_now, &
               sigma_for_field, last_valid_sigma, reduced_field_now, last_applied_field, ZDPlasKin_cfg(3), dtimeh, &
               field_update_needed)
        end if

        ! 逐步写出诊断量，便于检查输入功率、波形、相位切换和输运响应。
        ! 若 out_yanzheng.dat 过大，优先保持 enable_diag_output = .false.。
        if (enable_diag_output) then
          call write_diag_row(unit_diag, time, phase_code, power_density_target, reduced_field_now, &
             electron_field_now, electron_temperature_now, p_dtcj_now, ec, dtimeh)
      end if
      step_count = step_count + 1
      ! 控制台进度打印频率。
      ! 想让终端更安静或更密集，改这里的 100。
      if (mod(step_count, 100) == 0) then
        pulse_time_ns = max(time - t_cycle_start, 0.0d0) * 1.0d9
        write(*, '(1X,A,I6,A,1PE14.7,A,F10.3,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,I1)') &
             'pulse=', i, ' t=', time, ' t_local[ns]=', pulse_time_ns, ' NH3=', density(inh3), ' H2=', density(ih2), &
             ' N2(A3)=', density(in2a3), ' X_NH3[%]=', get_nh3_conversion(), ' E/N=', reduced_field_now, &
             ' Pin=', power_density_target, ' Te[K]=', electron_temperature_now, ' phase=', phase_code
      end if
    end do

    ! 每个脉冲结束后写一次脉冲级摘要。
    ! 如果你后续做“脉冲对脉冲”的对比，优先看 out_fraction.dat。
    phase_code = state_afterglow
    gas_neutral_density_now = get_gas_neutral_density()
    reduced_field_now = reduced_field_floor
    electron_field_now = reduced_field_now * gas_neutral_density_now * 1.0d6 * 1.0d-21
    call write_fraction_row(unit_fraction, time, reduced_field_now, phase_code, electron_field_now, electron_temperature_now)
    if (i < ipulses) then
      ! 更新下一个周期的起点和终点
      t_cycle_start = t_next_cycle
      t_next_cycle = t_cycle_start + period
    end if
  end do

  ! 算例结束后再写一份完整终态，便于保存最终密度分布
  call write_final_row(unit_final, time, reduced_field_now)

  close(unit_fraction)
  close(unit_final)
  if (enable_diag_output) close(unit_diag)
  if (enable_pulse_debug) close(unit_pulse_debug)

contains

  ! ---------------------------------------------------------------------------
  ! 辅助过程区
  ! ---------------------------------------------------------------------------

  subroutine validate_feed_definition()
    ! 检查进料定义是否合理：
    ! 一方面要求气相进料 x_nh3 + x_h2 + x_n2 在容差内等于 1，
    ! 另一方面要求各组分都不能为负。
    ! x_fe 仅在当前机理包含 FE 位点/表面态时用于初始化，不并入气相进料解释。
    double precision :: feed_sum

    feed_sum = x_nh3 + x_h2 + x_n2
    if (abs(feed_sum - 1.0d0) > feed_tolerance) then
      write(*, '(A,1PE12.4)') 'ERROR: x_NH3 + x_H2 + x_N2 must equal 1. Current sum = ', feed_sum
      stop 1
    end if
    if (x_nh3 < 0.0d0 .or. x_h2 < 0.0d0 .or. x_n2 < 0.0d0 .or. x_fe < 0.0d0) then
      write(*, '(A)') 'ERROR: negative feed fraction is not allowed.'
      stop 1
    end if
  end subroutine validate_feed_definition

  subroutine initialize_optional_species()
    ! 初始化可选输出物种：
    ! 若某个物种在当前机理中不存在，则只省略对应输出列，不作为错误终止
    integer :: k

    do k = 1, n_optional_species
      call find_optional_species(optional_targets(k), optional_idx(k), optional_present(k))
      if (.not. optional_present(k)) then
        write(*, '(A,A,A)') 'Optional species ', trim(optional_targets(k)), ' not found; omitting this output column.'
      end if
    end do
  end subroutine initialize_optional_species

  subroutine require_species_index(target_name, species_index, species_role)
    character(*), intent(in) :: target_name, species_role
    integer,      intent(out) :: species_index
    logical :: found

    call find_optional_species(target_name, species_index, found)
    if (.not. found) then
      write(*, '(A,A,A,A)') 'ERROR: required ', trim(species_role), ' <', trim(target_name), '> is missing from the current mechanism.'
      write(*, '(A)') 'ERROR: this paper-aligned driver expects the (S) surface proxy species to be present.'
      stop 1
    end if
  end subroutine require_species_index

  subroutine initialize_fe_species()
    ! FE/NFE/HFE/NHFE/NH2FE 被当作一个“要么全有、要么全无”的集合处理。
    ! 这样同一个驱动能同时兼容：
    ! 1. 纯气相/(S) 表面代理机理
    ! 2. 含 Fe 位点的催化表面机理
    logical :: fe_present(5)
    integer :: fe_count

    call find_optional_species('FE', ife, fe_present(1))
    call find_optional_species('NFE', infe, fe_present(2))
    call find_optional_species('HFE', ihfe, fe_present(3))
    call find_optional_species('NHFE', inhfe, fe_present(4))
    call find_optional_species('NH2FE', inh2fe, fe_present(5))

    fe_count = count(fe_present)
    if (fe_count == 0) then
      fe_species_enabled = .false.
      write(*, '(A)') 'Fe surface species not found; running without Fe state initialization.'
      return
    end if

    if (fe_count /= size(fe_present)) then
      write(*, '(A)') 'ERROR: Fe surface species set is incomplete in the current mechanism.'
      write(*, '(A)') 'ERROR: expected FE, NFE, HFE, NHFE, and NH2FE to be either all present or all absent.'
      stop 1
    end if

    fe_species_enabled = .true.
    write(*, '(A)') 'Fe surface species detected; initialization enabled.'
  end subroutine initialize_fe_species

  subroutine find_optional_species(target_name, species_index, found)
    ! 在当前机理物种表中按名称查找可选物种，
    ! 找到后返回对应索引；找不到则保留 found = .false.
    character(*), intent(in) :: target_name
    integer,      intent(out) :: species_index
    logical,      intent(out) :: found
    integer :: k

    species_index = 0
    found = .false.
    do k = 1, species_max
      if (trim(normalize_name(target_name)) == trim(normalize_name(species_name(k)))) then
        species_index = k
        found = .true.
        exit
      end if
    end do
  end subroutine find_optional_species

  function normalize_name(name_in) result(name_out)
    ! 统一物种名格式：左对齐并转成大写，
    ! 这样比较时不受前导空格和大小写差异影响
    character(*), intent(in) :: name_in
    character(species_length) :: name_out
    integer :: k, code

    name_out = adjustl(name_in)
    do k = 1, len_trim(name_out)
      code = iachar(name_out(k:k))
      if (code >= 97 .and. code <= 122) name_out(k:k) = achar(code - 32)
    end do
  end function normalize_name

  subroutine build_gas_neutral_mask()
    ! 构造“气相中性物种”掩码
    ! 这里定义的 N 只统计真正的气相中性物种。
    ! 电子、离子以及表面/催化剂相关态都不并入 E/N 背景数密度。
    ! 其中 (S) 物种参与反应体系，但不属于论文放电公式中的气相背景数密度。
    ! 如果你以后发现 E/N 明显不对，先检查这里是否把不该计入背景数密度的物种算进去了。
    integer :: k
    character(species_length) :: species_name_norm

    if (allocated(is_gas_neutral)) deallocate(is_gas_neutral)
    allocate(is_gas_neutral(species_max))

    do k = 1, species_max
      species_name_norm = normalize_name(species_name(k))
      is_gas_neutral(k) = .true.

      if (trim(species_name_norm) == 'E') is_gas_neutral(k) = .false.
      if (index(species_name_norm, '+') > 0) is_gas_neutral(k) = .false.
      if (index(species_name_norm, '-') > 0) is_gas_neutral(k) = .false.
      if (index(species_name_norm, '(S)') > 0) is_gas_neutral(k) = .false.

      select case (trim(species_name_norm))
      case ('FE', 'NH3FE', 'NH2FE', 'NHFE', 'NFE', 'HFE')
        is_gas_neutral(k) = .false.
      end select
    end do
  end subroutine build_gas_neutral_mask

  double precision function get_gas_neutral_density()
    ! 只累加气相中性物种的数密度，作为 E/N 换算中的背景数密度
    integer :: k

    get_gas_neutral_density = 0.0d0
    do k = 1, species_max
      if (is_gas_neutral(k)) get_gas_neutral_density = get_gas_neutral_density + density(k)
    end do
  end function get_gas_neutral_density

  double precision function get_mobility_si(mobility_n_value, neutral_density_value)
    ! ELEC_MOBILITY_N 的单位沿用当前代码：cm^-1 V^-1 s^-1。
    ! 这里仅复用已有换算链，把它换成 SI 迁移率 m^2 V^-1 s^-1。
    double precision, intent(in) :: mobility_n_value, neutral_density_value

    if (neutral_density_value <= neutral_density_floor) then
      get_mobility_si = -1.0d0
    else
      get_mobility_si = mobility_n_value * 100.0d0 / (neutral_density_value * 1.0d6)
    end if
  end function get_mobility_si

  subroutine calibrate_power_density_peak(neutral_density_0, electron_density_0, sigma_0_value, power_density_peak_value)
    ! 论文主文未直接给出功率密度峰值时，默认用目标 E/N 峰值反推功率密度峰值。
    ! 该校准仅用于让初始峰值 E/N 落入论文报道范围，不是论文原文直接输入。
    double precision, intent(in) :: neutral_density_0, electron_density_0
    double precision, intent(out) :: sigma_0_value, power_density_peak_value
    double precision :: mobility_si_local, mobility_n_local, electron_field_peak

    if (neutral_density_0 <= neutral_density_floor) then
      write(*, '(A)') 'ERROR: initial gas-neutral density is non-positive; cannot calibrate power density peak.'
      stop 1
    end if

    call ZDPlasKin_set_conditions(REDUCED_FIELD = reduced_field_peak_target)
    call ZDPlasKin_get_conditions(ELEC_MOBILITY_N = mobility_n_local)
    mobility_n = mobility_n_local

    mobility_si_local = get_mobility_si(mobility_n_local, neutral_density_0)
    if (.not. (mobility_si_local > 0.0d0)) then
      write(*, '(A)') 'ERROR: invalid initial ELEC_MOBILITY_N while calibrating power density peak.'
      stop 1
    end if

    sigma_0_value = q_element * (electron_density_0 * 1.0d6) * mobility_si_local
    if (.not. (sigma_0_value > sigma_floor)) then
      write(*, '(A)') 'ERROR: initial conductivity is non-positive; cannot calibrate power density peak.'
      stop 1
    end if

    electron_field_peak = reduced_field_peak_target * neutral_density_0 * 1.0d6 * 1.0d-21
    power_density_peak_value = sigma_0_value * electron_field_peak**2 * 1.0d-6
    if (.not. (power_density_peak_value > power_density_floor)) then
      write(*, '(A)') 'ERROR: calibrated power density peak is non-positive.'
      stop 1
    end if
  end subroutine calibrate_power_density_peak

  subroutine get_waveform_state(t_local_value, phase_value, segment_value, power_density_value, next_transition_value)
    ! 根据周期内局部时间，给出当前相位、所在分段和目标输入功率密度
    double precision, intent(in) :: t_local_value
    integer, intent(out) :: phase_value, segment_value
    double precision, intent(out) :: power_density_value, next_transition_value

    if (t_local_value < pulse_width_half - tolerance) then
      phase_value = state_discharge
      segment_value = segment_rise
      power_density_value = power_density_floor + (power_density_peak - power_density_floor) * &
           max(t_local_value, 0.0d0) / pulse_width_half
      next_transition_value = pulse_width_half
    else if (t_local_value < pulse_width - tolerance) then
      phase_value = state_discharge
      segment_value = segment_fall
      power_density_value = power_density_floor + (power_density_peak - power_density_floor) * &
           max(pulse_width - t_local_value, 0.0d0) / pulse_width_half
      next_transition_value = pulse_width
    else
      phase_value = state_afterglow
      segment_value = segment_afterglow
      power_density_value = power_density_floor
      next_transition_value = period
    end if
  end subroutine get_waveform_state

  logical function should_update_reduced_field(reduced_field_value, phase_value, segment_value)
    ! 仅当相位切换、分段切换，或 E/N 变化超过阈值时才重新 set_conditions
    ! 这样可以减少不必要的 BOLSIG 重求解，同时不改变目标波形
    double precision, intent(in) :: reduced_field_value
    integer, intent(in) :: phase_value, segment_value

    should_update_reduced_field = .false.
    if (first_field_update) then
      should_update_reduced_field = .true.
      return
    end if

    if (phase_value /= last_applied_phase) then
      should_update_reduced_field = .true.
      return
    end if

    if (segment_value /= last_applied_segment) then
      should_update_reduced_field = .true.
      return
    end if

    if (abs(reduced_field_value - last_applied_field) > field_update_tol_td) then
      should_update_reduced_field = .true.
    end if
  end function should_update_reduced_field

  subroutine apply_reduced_field_condition(reduced_field_value, phase_value, segment_value)
    ! 对 REDUCED_FIELD 的常规时序更新不使用 SOFT_RESET。
    ! readme.pdf 明确不建议规律性调用 SOFT_RESET；
    ! 同时 ZDPlasKin_timestep() 内部在 cfg 改变时会自行把 vode_istate 置为 1，
    ! 因而这里只需正常 set_conditions 即可。
    double precision, intent(in) :: reduced_field_value
    integer, intent(in) :: phase_value, segment_value

    call ZDPlasKin_set_conditions(REDUCED_FIELD = reduced_field_value)

    first_field_update = .false.
    last_applied_field = reduced_field_value
    last_applied_phase = phase_value
    last_applied_segment = segment_value
  end subroutine apply_reduced_field_condition

  double precision function get_step_size(phase_value, t_local_value, next_transition_value, remaining_time_value)
    ! 放电段和余晖段使用不同步长，并保证不跨过下一个分段边界
    integer, intent(in) :: phase_value
    double precision, intent(in) :: t_local_value, next_transition_value, remaining_time_value

    if (phase_value == state_discharge) then
      get_step_size = dtime_on
    else
      get_step_size = dtime_off
    end if
    get_step_size = min(get_step_size, max(next_transition_value - t_local_value, 0.0d0))
    get_step_size = min(get_step_size, max(remaining_time_value, 0.0d0))
  end function get_step_size

  double precision function get_nh3_conversion()
    ! 按论文定义返回 NH3 转化率，统一用百分数表示
    if (nh3_init_density > 0.0d0) then
      get_nh3_conversion = 100.0d0 * (nh3_init_density - density(inh3)) / nh3_init_density
    else
      get_nh3_conversion = 0.0d0
    end if
  end function get_nh3_conversion

  double precision function get_h2_net_generation()
    ! H2 净生成量定义为当前 H2 密度减去初始 H2 密度
    get_h2_net_generation = density(ih2) - h2_init_density
  end function get_h2_net_generation

  logical function should_trace_debug(pulse_index, t_local_value)
    integer, intent(in) :: pulse_index
    double precision, intent(in) :: t_local_value

    should_trace_debug = enable_pulse_debug .and. pulse_index <= debug_pulse_limit .and. &
         t_local_value <= debug_tlocal_limit
  end function should_trace_debug

  subroutine write_fraction_header(iunit)
    ! 摘要文件表头：对应每个脉冲结束时写出的摘要量
    integer, intent(in) :: iunit
    integer :: k

    write(iunit, '(A)', advance = 'no') 'pulse_end_time_s'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_E_over_N_Td'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_E_field_Vpm'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_phase'
    write(iunit, '(1X,A)', advance = 'no') 'e'
    write(iunit, '(1X,A)', advance = 'no') 'NH3'
    write(iunit, '(1X,A)', advance = 'no') 'H2'
    write(iunit, '(1X,A)', advance = 'no') 'H'
    write(iunit, '(1X,A)', advance = 'no') 'N'
    write(iunit, '(1X,A)', advance = 'no') 'NH'
    write(iunit, '(1X,A)', advance = 'no') 'NH2'
    write(iunit, '(1X,A)', advance = 'no') 'N2(A3)'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_Te_K'
    write(iunit, '(1X,A)', advance = 'no') 'N(S)'
    write(iunit, '(1X,A)', advance = 'no') 'H(S)'
    write(iunit, '(1X,A)', advance = 'no') 'NH(S)'
    write(iunit, '(1X,A)', advance = 'no') 'NH2(S)'
    if (fe_species_enabled) then
      write(iunit, '(1X,A)', advance = 'no') 'FE'
      write(iunit, '(1X,A)', advance = 'no') 'NFE'
      write(iunit, '(1X,A)', advance = 'no') 'HFE'
      write(iunit, '(1X,A)', advance = 'no') 'NHFE'
      write(iunit, '(1X,A)', advance = 'no') 'NH2FE'
    end if
    do k = 1, n_optional_species
      if (optional_present(k)) write(iunit, '(1X,A)', advance = 'no') trim(optional_targets(k))
    end do
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_NH3_conversion_pct'
    write(iunit, '(1X,A)') 'pulse_end_H2_net_generation'
  end subroutine write_fraction_header

  subroutine write_diag_header(iunit)
    ! 诊断文件表头：区分输入功率密度与诊断回算功率
    integer, intent(in) :: iunit

    write(iunit, '(A)', advance = 'no') 'time_s'
    write(iunit, '(1X,A)', advance = 'no') 'phase'
    write(iunit, '(1X,A)', advance = 'no') 'imposed_power_Wpcm3'
    write(iunit, '(1X,A)', advance = 'no') 'E_over_N_Td'
    write(iunit, '(1X,A)', advance = 'no') 'E_field_Vpm'
    write(iunit, '(1X,A)', advance = 'no') 'Te_K'
    write(iunit, '(1X,A)', advance = 'no') 'N(S)'
    write(iunit, '(1X,A)', advance = 'no') 'H(S)'
    write(iunit, '(1X,A)', advance = 'no') 'NH(S)'
    write(iunit, '(1X,A)', advance = 'no') 'NH2(S)'
    write(iunit, '(1X,A)', advance = 'no') 'joule_power_Wpcm3'
    write(iunit, '(1X,A)', advance = 'no') 'EC_mJpcm3'
    write(iunit, '(1X,A)') 'dtime_s'
  end subroutine write_diag_header

  subroutine write_pulse_debug_header(iunit)
    integer, intent(in) :: iunit

    write(iunit, '(A)') 'evt p s time tloc ph sg upd pow ne nn mu sig sigf sigl en_t en_a en_l cfg dt'
  end subroutine write_pulse_debug_header

  subroutine write_final_header(iunit)
    ! 终态文件表头：时间、最终 E/N 和机理中的全部物种
    integer, intent(in) :: iunit
    integer :: k

    write(iunit, '(A)', advance = 'no') 'final_time_s'
    write(iunit, '(1X,A)', advance = 'no') 'final_E_over_N_Td'
    do k = 1, species_max
      if (trim(normalize_name(species_name(k))) == 'E') then
        write(iunit, '(1X,A)', advance = 'no') 'e'
      else
        write(iunit, '(1X,A)', advance = 'no') trim(species_name(k))
      end if
    end do
    write(iunit, *)
  end subroutine write_final_header

  subroutine write_fraction_row(iunit, time_value, reduced_field_value, phase_value, field_value, te_value)
    ! 写入一个脉冲结束时的摘要行，便于做脉冲级统计和后处理
    integer, intent(in) :: iunit, phase_value
    double precision, intent(in) :: time_value, reduced_field_value, field_value, te_value
    integer :: k

    write(iunit, '(1PE16.8)', advance = 'no') time_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') reduced_field_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') field_value
    write(iunit, '(1X,I2)', advance = 'no') phase_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ie)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh3)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ih2)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ih)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(in_atom)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh2)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(in2a3)
    write(iunit, '(1X,1PE16.8)', advance = 'no') te_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ins)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ihs)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inhs)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh2s)
    if (fe_species_enabled) then
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(ife)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(infe)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(ihfe)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(inhfe)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh2fe)
    end if
    do k = 1, n_optional_species
      if (optional_present(k)) write(iunit, '(1X,1PE16.8)', advance = 'no') density(optional_idx(k))
    end do
    write(iunit, '(1X,1PE16.8)', advance = 'no') get_nh3_conversion()
    write(iunit, '(1X,1PE16.8)') get_h2_net_generation()
  end subroutine write_fraction_row

  subroutine write_diag_row(iunit, time_value, phase_value, imposed_power_value, reduced_field_value, &
       field_value, te_value, joule_power_value, ec_value, dtime_value)
    ! 写入单步诊断信息，主要用于检查输入功率、波形、相位和输运响应
    integer, intent(in) :: iunit, phase_value
    double precision, intent(in) :: time_value, imposed_power_value, reduced_field_value, field_value
    double precision, intent(in) :: te_value, joule_power_value, ec_value, dtime_value

    write(iunit, '(1PE16.8)', advance = 'no') time_value
    write(iunit, '(1X,I2)', advance = 'no') phase_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') imposed_power_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') reduced_field_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') field_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') te_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ins)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ihs)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inhs)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh2s)
    write(iunit, '(1X,1PE16.8)', advance = 'no') joule_power_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') ec_value
    write(iunit, '(1X,1PE16.8)') dtime_value
  end subroutine write_diag_row

  subroutine write_pulse_debug_row(iunit, event_label, pulse_index, step_index, time_value, t_local_value, &
       phase_value, segment_value, power_value, ne_value, neutral_density_value, mobility_value, sigma_value, &
       sigma_field_value, sigma_last_value, target_field_value, applied_field_value, cfg_field_value, dtime_value, &
       update_needed)
    integer, intent(in) :: iunit, pulse_index, step_index, phase_value, segment_value
    character(*), intent(in) :: event_label
    double precision, intent(in) :: time_value, t_local_value, power_value, ne_value, neutral_density_value
    double precision, intent(in) :: mobility_value, sigma_value, sigma_field_value, sigma_last_value
    double precision, intent(in) :: target_field_value, applied_field_value, cfg_field_value, dtime_value
    logical, intent(in) :: update_needed

    write(iunit, *) trim(event_label), pulse_index, step_index, time_value, t_local_value, phase_value, &
         segment_value, merge(1, 0, update_needed), power_value, ne_value, neutral_density_value, mobility_value, &
         sigma_value, sigma_field_value, sigma_last_value, target_field_value, applied_field_value, cfg_field_value, &
         dtime_value
    flush(iunit)
  end subroutine write_pulse_debug_row

  subroutine write_final_row(iunit, time_value, reduced_field_value)
    ! 写入算例结束时的全物种终态，便于保存最终密度分布
    integer, intent(in) :: iunit
    double precision, intent(in) :: time_value, reduced_field_value
    integer :: k

    write(iunit, '(1PE16.8)', advance = 'no') time_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') reduced_field_value
    do k = 1, species_max
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(k)
    end do
    write(iunit, *)
  end subroutine write_final_row

end program test_2reac
