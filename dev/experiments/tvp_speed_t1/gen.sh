# gen.sh name n1 tobs seed harm dmode llref doship cap qmult vars
name=$1; shift
sed -e "s/@N1@/$1/;s/@TOBS@/$2/;s/@SEED@/$3/;s/@HARM@/$4/;s/@DMODE@/$5/;s/@LLREF@/$6/;s/@DOSHIP@/$7/;s/@CAP@/$8/;s/@QMULT@/$9/" -e "s#@VARS@#${10}#" t1_prof.template.e > $name.e
GAUSS26_CFG="$(cd ../../../tests/gauss26_cfg_override && pwd -W)" timeout ${TMO:-1500} C:/gauss26/tgauss.exe -b -x $name.e > $name.log 2>&1
python summarize.py $name.log
