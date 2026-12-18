TESTS := tvdlf.log hll.log rest.log

include ../../test_rules.make

# Generate dependency rules for the tests
tvdlf.log: tvdlf.par
hll.log: hll.par
rest.log: rest.par
