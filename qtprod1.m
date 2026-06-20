 %% this function generates quaternion [U,S,V] which computed by our cross-block QT-SVD  
 %% Input: quaternion tensor  T =T0+ i T1+ j T2+ k T3. 

 %% Reference: J. Pan and M. Ng, "Block Diagonalization of Quaternion Circulant Matrices with Applications "   https://arxiv.org/abs/2302.04086  
 
function [AtB]=qtprod1(A, B,axis)
[n1,n2,n3]=size(A);
[k,n2,n3]=size(B);
s1=0;s2=0;
for i=1:n3
    s1=A(:,:,i)+s1;
    AA=s1;
    s2=B(:,:,i)+s2;
    BB=s2;
end
CC=AA*BB';
AtB=quaternion;
for i=1:n3
    AtB(:,:,i)=CC;
end



end

%% The following function gives quaternion svd for a quaternion matrix

function [u,sigma,v]=svd_qua(M,r)
[u0,s0,v0]=svd(M,0); 
u=u0(:,1:r); sigma=s0(1:r,1:r); v=v0(:,1:r);
end



