within SteadfastOMC;
package Guard "External C functions wrapping guard/steadfast_guard.c"
  function cct "Proved ride-through time over an SCR interval at pre-fault power p0"
    input Real scr_lo; input Real scr_hi; input Real p0; input Real H; input Real D;
    output Real t "proved time [s], 0 if nothing proved";
    output Integer proved;
  external "C" t = hfm_cct(scr_lo, scr_hi, p0, H, D, proved)
    annotation(IncludeDirectory="modelica://SteadfastOMC/Resources/Include", Include="#include \"hf_modelica.h\"");
  end cct;

  function admit "1 if (H, D) is proved for t_req over [scr_lo, scr_hi] at p0"
    input Real scr_lo; input Real scr_hi; input Real p0; input Real H; input Real D; input Real t_req;
    output Integer admitted; output Real t;
  external "C" admitted = hfm_admit(scr_lo, scr_hi, p0, H, D, t_req, t)
    annotation(IncludeDirectory="modelica://SteadfastOMC/Resources/Include", Include="#include \"hf_modelica.h\"");
  end admit;
end Guard;
