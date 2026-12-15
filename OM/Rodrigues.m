function vv_rotated = Rodrigues(vv,uu,delta)
% Rotates vector vv of angle delta around unit vector uu
vv_rotated = vv*cos(delta) + cross(uu,vv)*sin(delta) + uu*dot(uu,vv)*(1-cos(delta));
end