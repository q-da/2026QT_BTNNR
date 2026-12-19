function T=qt_fast_unbasis(A,B,axis)
T=zeros([size(A,1),size(A,2),size(A,3),4]);T(:,:,:,1)=real(A);
for j=1:3
    T(:,:,:,j+1)=axis(1,j)*imag(A)+axis(2,j)*real(B)+axis(3,j)*imag(B);
end
end
