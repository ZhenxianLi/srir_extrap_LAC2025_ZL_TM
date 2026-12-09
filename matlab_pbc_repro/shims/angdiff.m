function d = angdiff(a, b)
%ANGDIFF  Stand-in for the Navigation/Robotics toolbox function:
%  d = b - a wrapped to [-pi, pi). Two-argument form only.
%  angdiff 替身（两参数形式）：b-a 并折回 [-pi, pi)。
d = mod(b - a + pi, 2*pi) - pi;
end
