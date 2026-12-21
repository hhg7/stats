#!/usr/bin/env perl

use 5.044;
no source::encoding;
use warnings FATAL => 'all';
use autodie ':default';
use Cn::Util;
use Stats::LikeR qw(:all);

my $titanic = read_table(
	'titanic.csv',
	filter    => {gender => sub {$_ eq 'female'}}
);
view($titanic);
my $surv = value_counts($titanic, 'survived');
p $surv;
#$titanic = cfilter($titanic, remove => ['ticketno', 'embarked']);
=my $sex = agg($titanic, by => 'gender', agg => { gender => ['n']});
view($sex);
=my $sex_gb = agg($titanic, by => 'gender', agg => { survived => ['sum', 'n', 'mean'] });
#----
$titanic = assign($titanic, survived => sub { $_->{survived} eq 'yes' ? 1 : 0 });
my $gb = agg($titanic, by => 'gender', agg => { survived => ['sum', 'n', 'mean'] });
view($gb);
=end
$titanic = assign($titanic, survived => sub { $_->{survived} eq 'yes' ? 1 : 0});
view($titanic);
my $glm = glm(formula => 'survived ~ age + class + gender + fare', data => $titanic, family => 'binomial');
p $glm;
my @predict;
for (my $age = 10; $age <= 90; $age += 10) {
	push @predict, {
		age => $age, class => '3rd', gender => 'male', fare => 7.11
	};
}
#my $p = predict($glm, \@predict );
#p $p;
#$titanic = aoh2hoa( $titanic );
my $vc = value_counts($titanic, 'country');
p $vc;
