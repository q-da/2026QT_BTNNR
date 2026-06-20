%% function: quaternion fft for 3-order quaternion tensor on its 3rd dimension.
function [fT,M3_ufd]=qfft_ten(T,mu)
addpath('qtfm')
[n1,n2,m]=size(T);  
sM3=tens2mat(s(T),3);
xM3=tens2mat(x(T),3);
yM3=tens2mat(y(T),3);
zM3=tens2mat(z(T),3);

M3_ufd=quaternion(sM3,xM3,yM3,zM3);%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fM3=qfft(M3_ufd, mu, 'L');  

sfT=mat2tens(s(fM3),[n1,n2,m],3); %   use fT=fft(T,[],3) for standard fft
xfT=mat2tens(x(fM3),[n1,n2,m],3); 
yfT=mat2tens(y(fM3),[n1,n2,m],3); 
zfT=mat2tens(z(fM3),[n1,n2,m],3); 
fT=quaternion(sfT,xfT,yfT,zfT);
end
