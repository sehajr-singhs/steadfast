within HoldfastOMC;
model IEEE9GFM "OpenIPSL IEEE (WSCC) 9-bus system, generator 2 (bus 3) replaced by a Holdfast GFM behind a tie reactance"
  import Modelica.Constants.pi;
  inner OpenIPSL.Electrical.SystemBase SysData(S_b = 100000000, fn = 60);
  parameter Real Sn_gfm = 85e6 "GFM rating [VA]; P0 = 85 MW / Sn_gfm";
  parameter Real Xtie = 0.0 "extra tie reactance between the GFM bus and bus 3 [pu, system base]";
  parameter Real H_gfm = 2.0;
  parameter Real D_gfm = 10.0;
  parameter Real faultR = 0.0;
  parameter Real faultX = 0.0;
  parameter Real tF = 0.5 "fault start [s]";
  parameter Real Tf = 0.05 "fault duration [s]";
  parameter Integer faultBus = 9 "bus with the fault: 3..9 (one fault object per bus, only this one is switched on)";
  // network (data as in OpenIPSL.Examples.IEEE9.IEEE_9_Buses)
  OpenIPSL.Electrical.Branches.PSAT.TwoWindingTransformer T1(V_b = 16500, Vn = 16500, rT = 0, xT = 0.0576);
  OpenIPSL.Electrical.Branches.PSAT.TwoWindingTransformer T3(V_b = 13800, Vn = 13800, rT = 0, xT = 0.0586);
  OpenIPSL.Electrical.Branches.PSAT.TwoWindingTransformer T2(Sn = 100000000, V_b = 18000, Vn = 18000, rT = 0, xT = 0.0625);
  OpenIPSL.Electrical.Branches.PwLine line_6_4(G = 0, R = 0.017, X = 0.092, B = 0.079);
  OpenIPSL.Electrical.Branches.PwLine line_4_5(G = 0, R = 0.01, X = 0.085, B = 0.088);
  OpenIPSL.Electrical.Branches.PwLine line_9_6(G = 0, R = 0.039, X = 0.170, B = 0.179);
  OpenIPSL.Electrical.Branches.PwLine line_5_7(G = 0, R = 0.032, X = 0.161, B = 0.153);
  OpenIPSL.Electrical.Branches.PwLine line_8_9(G = 0, R = 0.0119, X = 0.1008, B = 0.1045);
  OpenIPSL.Electrical.Branches.PwLine line_7_8(G = 0, R = 0.0085, X = 0.072, B = 0.0745);
  OpenIPSL.Electrical.Branches.PwLine tie(G = 0, R = 0, X = max(Xtie, 1e-6), B = 0);
  OpenIPSL.Electrical.Loads.PSAT.VoltageDependent load5(V_b = 230000, v_0 = 0.995630859628167, Sn = 100000000, P_0 = 125000000, Q_0 = 50000000, angle_0 = -0.0696176932);
  OpenIPSL.Electrical.Loads.PSAT.VoltageDependent load6(V_b = 230000, v_0 = 1.012654326639182, Sn = 100000000, P_0 = 90000000, Q_0 = 30000000, angle_0 = -0.06435727083);
  OpenIPSL.Electrical.Loads.PSAT.VoltageDependent load8(V_b = 230000, v_0 = 1.015882581760390, Sn = 100000000, P_0 = 100000000, Q_0 = 35000000, angle_0 = 0.01269796844);
  OpenIPSL.Electrical.Buses.Bus B1(angle_0 = 0, v_0 = 1.04, V_b = 16500);
  OpenIPSL.Electrical.Buses.Bus B2(v_0 = 1.025, V_b = 18000, angle_0 = 0.16196655458);
  OpenIPSL.Electrical.Buses.Bus B3(v_0 = 1.025, V_b = 13800, angle_0 = 0.08141611894);
  OpenIPSL.Electrical.Buses.Bus B4(v_0 = 1.0258, V_b = 230000, angle_0 = -0.03869045885);
  OpenIPSL.Electrical.Buses.Bus B5(v_0 = 0.995630859628167, V_b = 230000, angle_0 = -0.0696176932);
  OpenIPSL.Electrical.Buses.Bus B6(v_0 = 1.012654326639182, V_b = 230000, angle_0 = -0.06435727083);
  OpenIPSL.Electrical.Buses.Bus B7(V_b = 230000, v_0 = 1.0258, angle_0 = 0.06492101218);
  OpenIPSL.Electrical.Buses.Bus B8(v_0 = 1.015882581760390, V_b = 230000, angle_0 = 0.01269796844);
  OpenIPSL.Electrical.Buses.Bus B9(V_b = 230000, v_0 = 1.0324, angle_0 = 0.03432539039);
  OpenIPSL.Examples.IEEE9.Generation_Groups.Gen1 gen1(V_b = 18000, v_0 = 1.025, height_1 = 0.05, tstart_1 = 2, refdisturb_1 = false,
    vref0 = 1.120103884682511, vf0 = 1.789323314329606, angle_0 = 0.161966652912444, P_0 = 163000000, Q_0 = 6653656.0198189);
  OpenIPSL.Examples.IEEE9.Generation_Groups.Gen3 gen3(v_0 = 1.04, angle_0 = 0, height_3 = 0.05, tstart_3 = 2, refdisturb_3 = false,
    V_b = 16500, vref0 = 1.095242742681042, vf0 = 1.082148046273888, P_0 = 71641021.4993680, Q_0 = 27045927.9594234);
  // GFM at its own bus BG, tie BG - B3. Power flow at BG from gen2's dispatch at B3 (85 MW, -10.86 Mvar) pushed through the tie.
  parameter Real P2 = 85000000/1e8, Q2 = -10859708.8920594/1e8;
  parameter Real V3r = 1.025*cos(0.08141611894), V3i = 1.025*sin(0.08141611894);
  parameter Real I3r = (P2*V3r + Q2*V3i)/1.025^2, I3i = (P2*V3i - Q2*V3r)/1.025^2 "conj(S/V) at B3";
  parameter Real VGr = V3r - max(Xtie, 1e-6)*I3i, VGi = V3i + max(Xtie, 1e-6)*I3r;
  parameter Real QG = Q2 + max(Xtie, 1e-6)*(I3r^2 + I3i^2);
  OpenIPSL.Electrical.Buses.Bus BG(v_0 = sqrt(VGr^2 + VGi^2), V_b = 13800, angle_0 = atan2(VGi, VGr));
  HoldfastOMC.GFM_VSM gfm(V_b = 13800, v_0 = sqrt(VGr^2 + VGi^2), angle_0 = atan2(VGi, VGr), P_0 = 85000000, Q_0 = QG*1e8,
    Sn = Sn_gfm, H = H_gfm, D = D_gfm);
  OpenIPSL.Electrical.Events.PwFault f3(R = faultR, X = faultX, t1 = if faultBus == 3 then tF else 1e6, t2 = if faultBus == 3 then tF + Tf else 1e6 + 1);
  OpenIPSL.Electrical.Events.PwFault f4(R = faultR, X = faultX, t1 = if faultBus == 4 then tF else 1e6, t2 = if faultBus == 4 then tF + Tf else 1e6 + 1);
  OpenIPSL.Electrical.Events.PwFault f5(R = faultR, X = faultX, t1 = if faultBus == 5 then tF else 1e6, t2 = if faultBus == 5 then tF + Tf else 1e6 + 1);
  OpenIPSL.Electrical.Events.PwFault f6(R = faultR, X = faultX, t1 = if faultBus == 6 then tF else 1e6, t2 = if faultBus == 6 then tF + Tf else 1e6 + 1);
  OpenIPSL.Electrical.Events.PwFault f7(R = faultR, X = faultX, t1 = if faultBus == 7 then tF else 1e6, t2 = if faultBus == 7 then tF + Tf else 1e6 + 1);
  OpenIPSL.Electrical.Events.PwFault f8(R = faultR, X = faultX, t1 = if faultBus == 8 then tF else 1e6, t2 = if faultBus == 8 then tF + Tf else 1e6 + 1);
  OpenIPSL.Electrical.Events.PwFault f9(R = faultR, X = faultX, t1 = if faultBus == 9 then tF else 1e6, t2 = if faultBus == 9 then tF + Tf else 1e6 + 1);
  // synchronism monitors
  Real dCOI "inertia-weighted machine angle (gen1, gen3) [rad]";
  Real wCOI "inertia-weighted machine speed deviation [pu]";
  Real rel "GFM angle minus machine COI angle, minus its pre-fault value [rad]";
  Real dSM "gen1 minus gen3 rotor angle, minus its pre-fault value [rad]";
  Real vG = gfm.v;
  Real vB3 = B3.v;
  parameter Real relInit(fixed = false);
  parameter Real dSMInit(fixed = false);
  discrete Boolean slipGFM(start = false, fixed = true) "|rel| reached pi";
  discrete Boolean slipSM(start = false, fixed = true) "|dSM| reached pi";
initial equation
  relInit = gfm.theta - dCOI;
  dSMInit = gen1.gen.delta - gen3.gen.delta;
equation
  dCOI = (12.8*gen1.gen.delta + 47.28*gen3.gen.delta)/(12.8 + 47.28);
  wCOI = (12.8*(gen1.gen.w - 1) + 47.28*(gen3.gen.w - 1))/(12.8 + 47.28);
  rel = gfm.theta - dCOI - relInit;
  dSM = gen1.gen.delta - gen3.gen.delta - dSMInit;
  when abs(rel) >= pi then
    slipGFM = true;
  end when;
  when abs(dSM) >= pi then
    slipSM = true;
  end when;
  connect(B2.p, gen1.pwPin);
  connect(B2.p, T2.p);
  connect(T2.n, B7.p);
  connect(gen3.pwPin, B1.p);
  connect(T1.p, B1.p);
  connect(B4.p, T1.n);
  connect(T3.p, B3.p);
  connect(T3.n, B9.p);
  connect(line_5_7.n, B7.p);
  connect(line_5_7.p, B5.p);
  connect(line_9_6.n, B9.p);
  connect(line_9_6.p, B6.p);
  connect(line_8_9.p, B9.p);
  connect(line_8_9.n, B8.p);
  connect(line_4_5.p, B5.p);
  connect(line_4_5.n, B4.p);
  connect(line_6_4.p, B6.p);
  connect(line_6_4.n, B4.p);
  connect(line_7_8.p, B7.p);
  connect(line_7_8.n, B8.p);
  connect(load5.p, B5.p);
  connect(load6.p, B6.p);
  connect(load8.p, B8.p);
  connect(gfm.p, BG.p);
  connect(tie.p, BG.p);
  connect(tie.n, B3.p);
  connect(f3.p, B3.p);
  connect(f4.p, B4.p);
  connect(f5.p, B5.p);
  connect(f6.p, B6.p);
  connect(f7.p, B7.p);
  connect(f8.p, B8.p);
  connect(f9.p, B9.p);
  annotation(experiment(StopTime = 5, Interval = 1e-3, Tolerance = 1e-6));
end IEEE9GFM;
