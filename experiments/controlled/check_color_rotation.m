function check_color_rotation
[here,~,~,ax]=mechanism_setup;rng(91321);rows={};
a=[2;-1;1];a=a/norm(a);K=[0 -a(3) a(2);a(3) 0 -a(1);-a(2) a(1) 0];theta=pi/3;R=eye(3)+sin(theta)*K+(1-cos(theta))*K*K;
for m=[5 6 20]
 T=quaternion(zeros(5,6,m),randn(5,6,m),randn(5,6,m),randn(5,6,m));rot=rotate(T,R);
 for method={'block_r1','block_r0','slice_r1','slice_r2','channels_r1'}
  f=mechanism_ops('value',T,method{1},ax);g=mechanism_ops('value',rot,method{1},ax);
  C=mechanism_ops('head',T,method{1},ax);D=mechanism_ops('head',rot,method{1},ax);
  P=mechanism_ops('prox',T,method{1},ax,.7);S=mechanism_ops('prox',rot,method{1},ax,.7);
  fe=abs(f-g)/max(1,abs(f));ce=r2_block_ops('norm',D-rotate(C,R))/max(1,r2_block_ops('norm',C));pe=r2_block_ops('norm',S-rotate(P,R))/max(1,r2_block_ops('norm',P));
  rows(end+1,:)={method{1},m,fe,ce,pe};
 end
end
checks=cell2table(rows,'VariableNames',{'Method','Frames','ObjectiveRotationError','HeadRotationError','ProxRotationError'});disp(checks);writetable(checks,fullfile(here,'color_rotation_checks.csv'));
end
function Y=rotate(T,R)
Y=quaternion(s(T),R(1,1)*x(T)+R(1,2)*y(T)+R(1,3)*z(T),R(2,1)*x(T)+R(2,2)*y(T)+R(2,3)*z(T),R(3,1)*x(T)+R(3,2)*y(T)+R(3,3)*z(T));
end
