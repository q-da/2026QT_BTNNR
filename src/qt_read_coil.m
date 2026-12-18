function views=qt_read_coil(root)
views=zeros(32,32,72,4);
for k=1:72
 file=fullfile(root,'data','coil100_object1',sprintf('obj1__%d.png',5*(k-1)));
 image=im2double(imread(file));assert(size(image,3)==3,'Expected original color views.');
 image=imresize(image,[32 32]);views(:,:,k,2:4)=reshape(image,32,32,1,3);
end
end
