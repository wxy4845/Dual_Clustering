function r = rotm_to_rotvec(R)
    axang = rotm2axang(R);
    r = axang(1:3) * axang(4);  % axis * angle
end