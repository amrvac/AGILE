TESTS := total-hlld.log mixed-tvdlf.log mixed-hllc.log mixed-hlld.log rope.log

include ../../test_rules.make

# Generate dependency rules for the tests
total-hlld.log: total-hlld.par
mixed-tvdlf.log: mixed-tvdlf.par
mixed-hllc.log: mixed-hllc.par
mixed-hlld.log: mixed-hlld.par
rope.log: rope.par
