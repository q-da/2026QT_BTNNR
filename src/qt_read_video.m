function [T,meta]=qt_read_video(file,width,height,frames)
% Reproduce the supplied readdata conversion and its subsequent transpose.
fid=fopen(file,'rb');assert(fid>=0,'Cannot open %s',file);clean=onCleanup(@()fclose(fid));
T=zeros(height,width,frames,4);
for k=1:frames
 [Y,n]=fread(fid,[width,height],'uint8=>double');assert(n==width*height,'Not enough video frames.');
 [U,n]=fread(fid,[width/2,height/2],'uint8=>double');assert(n==width*height/4);
 [V,n]=fread(fid,[width/2,height/2],'uint8=>double');assert(n==width*height/4);
 U=kron(U,ones(2));V=kron(V,ones(2));
 R=min(max(Y+1.140*(V-128),0),255)/255;
 G=min(max(Y+.395*(U-128)-.581*(V-128),0),255)/255;
 B=min(max(Y+2.032*(U-128),0),255)/255;
 T(:,:,k,2)=R';T(:,:,k,3)=G';T(:,:,k,4)=B';
end
meta=struct('file',file,'width',width,'height',height,'frames',frames,...
 'range',[0 1],'conversion','Exact supplied readdata coefficients; no alternative YUV standard substituted');
end
