TESTS := unsplit.log tvdlf.log hllc.log hlld.log part.log rest.log

include ../../test_rules.make

# Generate dependency rules for the tests
unsplit.log: unsplit.par
tvdlf.log: tvdlf.par
hllc.log: hllc.par
hlld.log: hlld.par
part.log: part.par
rest.log: rest.par
