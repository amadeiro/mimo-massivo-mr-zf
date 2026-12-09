function p = mm_params()

p.M        = 100;
p.K        = 10;
p.tau_c    = 200;

p.R        = 500;
p.rmin     = 35;

p.fc       = 2e9;
p.n        = 3;
p.sigma_sh = 8;

p.B        = 20e6;
p.NF       = 9;
p.Pd_dBm   = 40;
p.Pu_dBm   = 23;
p.useEdgeSNR  = true;
p.snr_edge_dB = 10;

p.Nd       = 300;
p.Nr       = 200;
end
