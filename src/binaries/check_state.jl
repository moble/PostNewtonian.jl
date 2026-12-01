# `required_variables` and `check_state`, the contract of a state type.
#
# `required_variables` lists the variables that each trait of a binary needs.  `check_state`
# returns a list of problems, so that the source does not depend on `Test`, and checks five
# things: the traits are constants when the code is compiled; every required variable
# evaluates and is type-stable; every field is a quantity of the vocabulary; the type
# survives a change of number type; and a state of `Float64` is `isbits`, and its variables
# allocate nothing.
