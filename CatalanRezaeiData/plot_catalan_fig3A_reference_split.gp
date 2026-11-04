set terminal pngcairo size 1200,800
set output 'catalan_fig3A_reference_split.png'
set xlabel 'Reactor height (m)'
set ylabel 'Methane conversion (%)'
set xrange [0:1.2]
set yrange [0:100]
set grid
set key top left

plot \
    'catalan_fig3A_catalan1065.dat' using 1:2 with lines lw 2 lc rgb '#111111' dt (10,8) title 'Catalan predicted 1065C (cat)', \
    'catalan_fig3A_catalan1040.dat' using 1:2 with lines lw 3 lc rgb '#c91414' title 'Catalan predicted 1040C (cat)', \
    'catalan_fig3A_catalan1040_noncat.dat' using 1:2 with lines lw 2 lc rgb '#2f63b8' dt (4,6) title 'Catalan predicted 1040C (non-cat)', \
    'catalan_fig3A_upham_exp1065.dat' using 1:2 with points pt 2 ps 1.4 lc rgb '#666666' title 'Upham exp 1065C', \
    'catalan_fig3A_upham_exp1040.dat' using 1:2 with points pt 7 ps 1.2 lc rgb '#cf2f2f' title 'Upham exp 1040C'
