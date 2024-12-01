dirlist=$(find . -type d -regex ".*hr_.*")

for dir in $dirlist
do
    echo "Running simulation in $dir"
    cd $dir
    ../../../build/cgcfilaments -in cgc_input.json
    cd ../
done