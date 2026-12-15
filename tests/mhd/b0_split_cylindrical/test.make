TESTS := unsplit.log tvdlf.log hlld.log rope.log

include ../../test_rules.make

# Generate dependency rules for the tests
unsplit.log: unsplit.par
tvdlf.log: tvdlf.par
hlld.log: hlld.par
rope.log: rope.par
