within SteadfastOMC;
model GuardedSMIB "SMIB whose (H, D) is chosen by the C guard before the fault, from the SCR interval the inverter knows"
  extends SMIB(final H = H_used, final D = D_used, final Tf = Tf_used);
  parameter Real scr_lo = 3.0 "lower end of the SCR interval given to the guard";
  parameter Real scr_hi = 3.0 "upper end";
  parameter Real H_prop = 2.0 "proposed inertia (tuner)";
  parameter Real D_prop = 10.0 "proposed damping (tuner)";
  parameter Real t_req = 0.04 "required ride-through [s]";
  parameter Real H_fb = 8.0 "fallback inertia when the proposal is rejected";
  parameter Real D_fb = 40.0 "fallback damping";
  parameter Integer faultMode = 0 "0: sag lasts Tf_req; 1: sag lasts the guard's proved time minus dT";
  parameter Real Tf_req = 0.04;
  parameter Real dT = 1e-3;
  parameter Integer admitted = SteadfastOMC.Guard.admit(scr_lo, scr_hi, P0, H_prop, D_prop, t_req) annotation(Evaluate=false);
  parameter Real cct_prop = SteadfastOMC.Guard.cct(scr_lo, scr_hi, P0, H_prop, D_prop) annotation(Evaluate=false);
  parameter Real H_used = if admitted == 1 then H_prop else H_fb annotation(Evaluate=false);
  parameter Real D_used = if admitted == 1 then D_prop else D_fb annotation(Evaluate=false);
  parameter Real cct_used = SteadfastOMC.Guard.cct(scr_lo, scr_hi, P0, H_used, D_used) annotation(Evaluate=false);
  parameter Real Tf_used = if faultMode == 1 then max(cct_used - dT, 0.0) else Tf_req annotation(Evaluate=false);
  Real cctOut, cctPropOut, HOut, DOut, TfOut, admOut "copies of the guard decision, kept as states so they reach the result file";
initial equation
  cctOut = cct_used; cctPropOut = cct_prop; HOut = H_used; DOut = D_used; TfOut = Tf_used; admOut = admitted;
equation
  der(cctOut) = 0; der(cctPropOut) = 0; der(HOut) = 0; der(DOut) = 0; der(TfOut) = 0; der(admOut) = 0;
end GuardedSMIB;
