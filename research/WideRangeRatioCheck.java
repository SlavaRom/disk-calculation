import org.backend.diploma.math.*;
import java.util.Locale;
public class WideRangeRatioCheck {
 public static void main(String[] args) {
  var p=new Parameters(.2,.03,.3,.2,.25,.5,.4,.7,.1,1,.7658933856277145,.05,.1);
  var r=new DiskCalculator().calculate(new CalculationRequest(p,new Settings(0,50,.05,true)));
  System.out.println("precision="+r.getDPrecision());
  for(var m:r.getModes()) System.out.println("beta="+m.getBeta()+" w="+m.getOmega());
  for(var h:r.getIntersections()) {
   var x=h.getFirst(); var y=h.getSecond();
   System.out.printf(Locale.ROOT,"refined=%s a0=%.16g Omega=%.16g sigma1=%.16g sigma2=%.16g q1=%.16g q2=%.16g R=%.16g%n",h.getRefined(),h.getX(),h.getY(),x.getSigma(),y.getSigma(),x.getOmega()-x.getSigma(),y.getOmega()-y.getSigma(),(y.getOmega()-y.getSigma())/(x.getOmega()-x.getSigma()));
  }
 }
}
