function Q=r2_fft(T,mu,inverse)
% Real-component evaluation of the same left-sided temporal QFFT.
% It avoids repeated path changes and array unfolding in the supplied wrapper.
% Raw forward FFT and 1/n inverse FFT; NOT the unitary convention by default.
if nargin<3,inverse=false;end
A=cat(4,s(T),x(T),y(T),z(T));
if inverse,F=ifft(A,[],3);else,F=fft(A,[],3);end
C=real(F);I=imag(F);a=x(mu);b=y(mu);c=z(mu);
Q=quaternion(C(:,:,:,1)-a*I(:,:,:,2)-b*I(:,:,:,3)-c*I(:,:,:,4),...
 C(:,:,:,2)+a*I(:,:,:,1)+b*I(:,:,:,4)-c*I(:,:,:,3),...
 C(:,:,:,3)+b*I(:,:,:,1)+c*I(:,:,:,2)-a*I(:,:,:,4),...
 C(:,:,:,4)+c*I(:,:,:,1)+a*I(:,:,:,3)-b*I(:,:,:,2));
end
