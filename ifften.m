
%% the following function gives tensor obtained from iqfft on a tensor.
function iTen=ifften(Ten,mu)

[n1,n2,n3]=size(Ten);
sMtens=tens2mat(s(Ten),3);
xMtens=tens2mat(x(Ten),3);
yMtens=tens2mat(y(Ten),3);
zMtens=tens2mat(z(Ten),3);

Qtens=quaternion(sMtens,xMtens,yMtens,zMtens);
iqTen=iqfft(Qtens, mu, 'L');

STen=mat2tens(s(iqTen),[n1,n2,n3],3);
XTen=mat2tens(x(iqTen),[n1,n2,n3],3);
YTen=mat2tens(y(iqTen),[n1,n2,n3],3);
ZTen=mat2tens(z(iqTen),[n1,n2,n3],3);

iTen=quaternion(STen,XTen,YTen,ZTen);

end