* Prepara los insumos de Stata desde la raíz del repositorio.
set more off
args raiz

if `"`raiz'"' != "" {
    cd `"`raiz'"'
}

foreach base in Hogar Viajes Etapas {
    capture confirm file "Data/`base'_ENMODO18.xlsx"
    if _rc {
        display as error "Falta Data/`base'_ENMODO18.xlsx. Ejecuta run.do desde la raíz del repositorio."
        exit 601
    }
}

do "stata/Paso_1_tessis.do"
do "stata/Paso_2_tesis.do"
do "stata/Paso_3_tesis.do"
