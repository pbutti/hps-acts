// Reference dump of every Track/TrackState in an slcio file, read by lcsim itself (the code that wrote the file).
// The hps-acts test lcio_trackstates compares the patched C++ LCIO reader with this dump, value by value.
// Run it with tools/lcsim_trackstate_reference.sh (compiles this driver and runs the hps-java job manager).
//
// Output, whitespace separated, one line per track and one per TrackState:
//   T <seq> <event#> <collection> <track index> <nStates> <chi2> <ndf>
//   S <seq> <event#> <collection> <track index> <state index> <location> d0 phi omega z0 tanLambda bLocal cov[15] ref[3]
// <seq> is the 0-based position of the event in the file (event numbers need not be unique).
// Floats are printed with 9 significant digits, which round-trips the single-precision values stored in the file.
import java.io.FileNotFoundException;
import java.io.PrintWriter;
import java.util.List;
import org.lcsim.event.EventHeader;
import org.lcsim.event.Track;
import org.lcsim.event.TrackState;
import org.lcsim.util.Driver;

public class LcsimTrackStateDumpDriver extends Driver {
    private String outputFile = "trackstates_lcsim.txt";
    private PrintWriter out;
    private int nEvents = 0;
    private int nStates = 0;

    public void setOutputFile(String outputFile) { this.outputFile = outputFile; }

    private static String f(double x) { return String.format("%.9g", (float) x); }

    @Override
    protected void startOfData() {
        try {
            out = new PrintWriter(outputFile);
        } catch (FileNotFoundException e) {
            throw new RuntimeException(e);
        }
    }

    @Override
    protected void process(EventHeader event) {
        for (List<Track> tracks : event.get(Track.class)) {
            String coll = event.getMetaData(tracks).getName();
            for (int it = 0; it < tracks.size(); ++it) {
                Track trk = tracks.get(it);
                List<TrackState> states = trk.getTrackStates();
                out.println("T " + nEvents + " " + event.getEventNumber() + " " + coll + " " + it + " " + states.size() + " "
                        + f(trk.getChi2()) + " " + trk.getNDF());
                for (int is = 0; is < states.size(); ++is) {
                    TrackState ts = states.get(is);
                    StringBuilder sb = new StringBuilder();
                    sb.append("S ").append(nEvents).append(' ').append(event.getEventNumber()).append(' ').append(coll).append(' ').append(it)
                      .append(' ').append(is).append(' ').append(ts.getLocation());
                    for (double v : new double[] {ts.getD0(), ts.getPhi(), ts.getOmega(), ts.getZ0(),
                                                  ts.getTanLambda(), ts.getBLocal()})
                        sb.append(' ').append(f(v));
                    for (double v : ts.getCovMatrix()) sb.append(' ').append(f(v));
                    for (double v : ts.getReferencePoint()) sb.append(' ').append(f(v));
                    out.println(sb);
                    ++nStates;
                }
            }
        }
        ++nEvents;
    }

    @Override
    protected void endOfData() {
        out.close();
        System.out.println("LcsimTrackStateDumpDriver: " + nEvents + " events, " + nStates + " track states -> "
                + outputFile);
    }
}
