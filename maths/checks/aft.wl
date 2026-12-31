(* Differentiate the five survival laws in observed time. Compare with
   the event scores used by .score(), including the log-time Jacobian. *)
$HistoryLength = 0;
positive = t > 0 && s > 0 && a > 0;
u = t/s;
z = Log[u];
survival = {Exp[-u], Exp[-u^a], Erfc[z/(a Sqrt[2])]/2,
            1/(1 + u^a), Gamma[a, u]/Gamma[a]};
logTimeDensity = {u Exp[-u], a u^a Exp[-u^a],
                  Exp[-z^2/(2 a^2)]/(a Sqrt[2 Pi]),
                  a u^a/(1 + u^a)^2, u^a Exp[-u]/Gamma[a]};
event = logTimeDensity/t;
scores = MapThread[TrueQ[FullSimplify[#1 == #2, positive]] &,
                   {-D[survival, t], event}];

(* Log-logistic moments in .aft(), integrating against the density of U^a. *)
moment = Integrate[v^r/(1 + v)^2, {v, 0, Infinity}, Assumptions -> 0 < r < 1];
checkMoment = TrueQ[FullSimplify[moment == Pi r/Sin[Pi r], 0 < r < 1]];

(* calibrate_quartiles sets the arithmetic moments of the auxiliary. *)
variance = Log[1 + (d/a)^2];
location = Log[a] - variance/2;
raw[k_] := Exp[k location + k^2 variance/2];
calibration = TrueQ[FullSimplify[raw[1] == a && raw[2] - raw[1]^2 == d^2,
                                  a > 0 && d > 0]];
Print["Event densities (exponential, Weibull, log-normal, log-logistic, gamma) ", scores];
Print["Log-logistic moment ", checkMoment, "   auxiliary calibration ", calibration];
Exit[If[TrueQ[scores == ConstantArray[True, 5] && checkMoment && calibration], 0, 1]]
