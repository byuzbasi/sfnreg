# Always resolve the immutable study config from the installed package.
test_config <- yaml::read_yaml(system.file("config","study.yml",package="sfnreg",mustWork=TRUE))
