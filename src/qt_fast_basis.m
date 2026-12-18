function [A,B]=qt_fast_basis(T,axis)
% Orthonormal quaternion basis change, performed once rather than each step.
C1=axis(1,1)*T(:,:,:,2)+axis(1,2)*T(:,:,:,3)+axis(1,3)*T(:,:,:,4);
C2=axis(2,1)*T(:,:,:,2)+axis(2,2)*T(:,:,:,3)+axis(2,3)*T(:,:,:,4);
C3=axis(3,1)*T(:,:,:,2)+axis(3,2)*T(:,:,:,3)+axis(3,3)*T(:,:,:,4);
A=complex(T(:,:,:,1),C1);B=complex(C2,C3);
end
