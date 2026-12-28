within SteadfastOMC;
model GFM_VSM "OpenIPSL-compatible phasor GFM inverter: VSM swing (verify/model.py), EMF E behind XV, circular current limit by a grown virtual reactance"
  extends OpenIPSL.Electrical.Essentials.pfComponent(final enabledisplayPF=false, final enablefn=false,
    final enableangle_0=true, final enablev_0=true, final enableQ_0=true, final enableP_0=true,
    final enableV_b=true, final enableS_b=true);
  import CM = Modelica.ComplexMath;
  import Complex;
  parameter Real Sn = 100e6 "inverter rating [VA]";
  parameter Real XV = 0.15 "virtual reactance [pu, inverter base]";
  parameter Real Imax = 1.2 "current limit [pu, inverter base]";
  parameter Real H = 2.0 "virtual inertia [s]";
  parameter Real D = 10.0 "damping [pu, inverter base]";
  parameter Real W0 = 2*Modelica.Constants.pi*fn;
  OpenIPSL.Interfaces.PwPin p(vr(start = vr0), vi(start = vi0), ir(start = -CM.real(I0)), ii(start = -CM.imag(I0)));
protected
  parameter Real kS = S_b/Sn "system base -> inverter base for power and current";
  parameter Real Xs = XV*kS "XV on system base";
  parameter Real Imax_s = Imax/kS "Imax on system base";
  parameter Complex Vt0 = CM.fromPolar(v_0, angle_0);
  parameter Complex I0 = Complex(P_0/S_b, -Q_0/S_b)/CM.conj(Vt0) "injected current, system base";
  parameter Complex E0 = Vt0 + Complex(0, Xs)*I0;
  parameter Real vr0 = CM.real(Vt0);
  parameter Real vi0 = CM.imag(Vt0);
public
  parameter Real E = CM.abs(E0) "internal EMF magnitude, from the power flow";
  parameter Real theta0 = CM.arg(E0);
  parameter Real P0 = P_0/Sn "power set point [pu, inverter base]";
  Real theta(start = theta0, fixed = true) "EMF angle in the synchronous frame [rad]";
  Real w(start = 0, fixed = true) "speed deviation [pu]";
  Real dEr, dEi, Xvir "virtual reactance actually used (system base)";
  Real Ir, Ii "injected current, system base";
  Real P "power [pu, inverter base]";
  Real Iabs "|I| [pu, inverter base]";
  Real v "terminal voltage magnitude";
  Boolean limiting = Xvir > Xs*(1 + 1e-9);
equation
  dEr = E*cos(theta) - p.vr;
  dEi = E*sin(theta) - p.vi;
  Xvir = max(Xs, sqrt(dEr^2 + dEi^2)/Imax_s);
  Ir = dEi/Xvir;
  Ii = -dEr/Xvir;
  p.ir = -Ir;
  p.ii = -Ii;
  P = (E*cos(theta)*Ir + E*sin(theta)*Ii)*kS;
  Iabs = sqrt(Ir^2 + Ii^2)*kS;
  v = sqrt(p.vr^2 + p.vi^2);
  der(theta) = W0*w;
  2*H*der(w) = P0 - P - D*w;
end GFM_VSM;
