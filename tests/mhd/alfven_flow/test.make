TESTS := hlld.log

include ../../test_rules.make

# hlld.log: HLLD on an Alfven wave carried by a fast flow (see mod_usr.fpp).
# Without the GLM face states of B_n and psi (modify_face_states) the density
# grows a grid-scale mode along z, check_box stops the run at time_max and
# the log is left incomplete.
hlld.log: hlld.par
