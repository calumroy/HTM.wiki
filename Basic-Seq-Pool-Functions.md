# The sequence Pooler functions
The sequence pooler is outlined below with the followig functions. (Note this is old code and closely resembles Numetas white paper on the HTM)

```python
    def deleteSegments(self, c, i):
        # Delete the segments that have no synapses in them.
        # Also delete the most unused segments if too many exist.
        # This should only be done before or after learning since a
        # segments index in a cells segments list is used for learning.
        deleteSegments = []
        # This is a list of the indicies of the segments that will be deleted
        #print "Delete seg in Cell i = %s" % i
        for s in range(len(c.cells[i].segments)):
            if len(c.cells[i].segments[s].synapses) == 0:
                deleteSegments.append(c.cells[i].segments[s])
        for d in deleteSegments:
            c.cells[i].segments.remove(d)

        deleteSegments = []
        numSegments = len(c.cells[i].segments)
        if numSegments > self.maxNumSegments:
            # The max number of segments allowed has been reached.
            # Find the most unused segment and delete it.
            deleteSegments = self.findLeastUsedSeg(c, i)
        for d in deleteSegments:
            c.cells[i].segments.remove(d)

    def findLeastUsedSeg(self, c, i):
        # Find the most unused segment from the column c cell i
        # segments list. Return it in a list.
        leastUsedSeg = []
        unusedSegment = None
        oldestTime = None

        for s in c.cells[i].segments:
            if (((s.sequenceSegment < oldestTime) and s.sequenceSegment != 0)
               or oldestTime is None):
                oldestTime = s.sequenceSegment
                unusedSegment = s
        leastUsedSeg = [unusedSegment]
        return leastUsedSeg

    def deleteWeakSynapses(self, c, i, segIndex):
        # Delete the synapses that have a permanence
        # value that is too low from the segment.
        deleteActiveSynapses = []
        # This is a list of the indicies of the
        # active synapses that will be deleted
        for syn in c.cells[i].segments[segIndex].synapses:
            if syn.permanence < self.connectPermanence:
                deleteActiveSynapses.append(syn)
        for d in deleteActiveSynapses:
            c.cells[i].segments[segIndex].synapses.remove(d)
        #print "     deleted %s number of synapses"%(len(deleteActiveSynapses))

```

```python
    def randomActiveSynapses(self, c, i, s, timeStep):
        # Randomly add self.newSynapseCount-len(synapses) number of Synapses
        # that connect with cells that are active
        #print "randomActiveSynapses time = %s"%timeStep
        synapseList = []
        # A list of all potential synapses that are active
        for l in range(len(self.columns)):
        # Can't use c since c already represents a column
            for m in self.columns[l]:
                for j in range(len(m.learnStateArray)):
                    if self.learnState(m, j, timeStep) is True:
                        #print "time = %s synapse ends at
                        # active cell x,y,i = %s,%s,%s"%(timeStep,m.pos_x,m.pos_y,j)
                        synapseList.append(Synapse(m.pos_x, m.pos_y, j, self.cellSynPermanence))
        # Take a random sample from the list synapseList
        # Check that there is at least one segment
        # and the segment index isnot -1 meaning
        # it's a new segment that hasn't been created yet.
        if len(c.cells[i].segments) > 0 and s != -1:
            numNewSynapses = self.newSynapseCount-len(c.cells[i].segments[s].synapses)
        else:
            numNewSynapses = self.newSynapseCount
        # Make sure that the number of new synapses
        # to choose isn't larger than the
        #total amount of active synapses to choose from but is larger than zero.
        if numNewSynapses > len(synapseList):
            numNewSynapses = len(synapseList)
        if numNewSynapses <= 0:
            numNewSynapses = 0
            #print "%s new synapses from len(synList) =
            # %s" %(numNewSynapses,len(synapseList))
            # return an empty list. This means this
            # segment has too many synapses already
            return []
        return random.sample(synapseList, numNewSynapses)
```

```python
    def getActiveSegment(self, c, i, t):
        # Returns a sequence segment if there are none
        # then returns the most active segment
        highestActivity = 0
        mostActiveSegment = -1
        for s in c.cells[i].segments:
            activeState = 1
            activity = self.segmentActive(s, t, activeState)
            if s.sequenceSegment == t:
                #print "RETURNED SEQUENCE SEGMENT"
                return s
            else:
                mostActiveSegment = s
                if activity > highestActivity:
                    highestActivity = activity
                    mostActiveSegment = s
        return mostActiveSegment

    def segmentHighestScore(self, s, timeStep):
        # Only cells scores that are in active columns
        # in the current timeStep are checked.
        # Cells score are updated whenever they are in an
        # active column. This prevents scores getting stale.
        highestScoreCount = 0
        for i in range(len(s.synapses)):
            x = s.synapses[i].pos_x
            y = s.synapses[i].pos_y
            cell = s.synapses[i].cell
            if self.columnActiveState(self.columns[y][x], timeStep) is True:
                if self.columns[y][x].cells[cell].score > highestScoreCount:
                    highestScoreCount = self.columns[y][x].cells[cell].score
        return highestScoreCount

    def segmentActive(self, s, timeStep, state):
        # For Segment s check if the number of
        # synapses with the state "state" is larger then
        # the self.activationThreshold.
        # state is -1 = predictive state, 1 = active, 2 = learn state
        # if so return the number of synpases with the state
        count = 0
        for i in range(len(s.synapses)):
            # Only check synapses that have a large enough permanence
            if s.synapses[i].permanence > self.connectPermanence:
                x = s.synapses[i].pos_x
                y = s.synapses[i].pos_y
                cell = s.synapses[i].cell
                if state == 1:  # 1 is active state
                    if self.activeState(self.columns[y][x], cell, timeStep) is True:
                        count += 1
                elif state == -1:  # -1 is predictive state
                    if self.predictiveState(self.columns[y][x], cell, timeStep) is True:
                        count += 1
                elif state == 2:    # 2 is learn state
                    if self.learnState(self.columns[y][x], cell, timeStep) is True:
                        count += 1
                else:
                    print "ERROR state is not a -1 predictive or 1 active or 2 learn"
        #if state==1:    # Used for printing only
        #    print" count = %s activeThreshold=%s"%
        # (count, self.activationThreshold)
        if count > self.activationThreshold:
            #print"         %s synapses were active on segment"%count
            # If the state is active then those synapses
            # in the segment have activated the
            # segment as being a sequence segment i.e.
            # the segment is predicting that the cell
            # will be active on the next time step.
            if state == 1:  # 1 is active state
                s.sequenceSegment = timeStep
            return count
        else:
            return 0

    def segmentNumSynapsesActive(self, s, timeStep, onCell):
        # For Segment s find the number of active synapses.
        # Synapses whose end is on an active cell or column. If the onCell is
        # true then we find the synapses that end on active cells.
        # If the onCell is false we find the synapses
        # that end on a column that is active.
        count = 0
        for i in range(len(s.synapses)):
            x = s.synapses[i].pos_x
            y = s.synapses[i].pos_y
            cell = s.synapses[i].cell
            if onCell is True:
                if self.activeState(self.columns[y][x], cell, timeStep) is True:
                    count += 1
            else:
                if self.columnActiveState(self.columns[y][x], timeStep) is True:
                    count += 1
        return count

    def getBestMatchingSegment(self, c, i, timeStep, onCell):
        # This routine is agressive. The permanence value is allowed to be less
        # then connectedPermance and activationThreshold > number of active Synpses > minThreshold
        # We find the segment who was most predicting for the current timestep and call
        # this the best matching segment.
        # This means we need to find synapses that where active at timeStep.
        # Note that this function is already called with time timeStep-1
        h = 0   # mostActiveSegmentIndex
        # Look through the segments for the one with the most active synapses
        #print "getBestMatchingSegment for x,y,c =
        #%s,%s,%s num segs = %s"%(c.pos_x,c.pos_y,i,len(c.cells[i].segments))
        for g in range(len(c.cells[i].segments)):
            # Find synapses that are active at timeStep
            currentSegSynCount = self.segmentNumSynapsesActive(c.cells[i].segments[g], timeStep, onCell)
            mostActiveSegSynCount = self.segmentNumSynapsesActive(c.cells[i].segments[h], timeStep, onCell)
            if currentSegSynCount > mostActiveSegSynCount:
                h = g
                #print "\n new best matching segment found for h = %s\n"%h
                #print "segIndex = %s num of syn = %s num active syn =
                #"%(h,len(c.cells[i].segments[h].synapses),currentSegSynCount)
                #print "segIndex = %s"%(h)
        # Make sure the cell has at least one segment
        if len(c.cells[i].segments) > 0:
            if self.segmentNumSynapsesActive(c.cells[i].segments[h], timeStep, onCell) > self.minThreshold:
                #print "returned the segment index (%s) which
                #HAD MORE THAN THE MINTHRESHOLD SYNAPSES"%h
                return h    # returns just the index to the
                #most active segment in the cell
        #print "returned no segment. None had enough active synapses return -1"
        return -1   # -1 means no segment was active
        #enough and a new one will be created.

    def getBestMatchingCell(self, c, timeStep):
        # Return the cell and the segment that is most matching in the column.
        # If no cell has a matching segment (no segment has more
        # then minThreshold synapses active)
        # then return the cell with the fewest segments
        # Nupic doen't return the cell with the fewest segments.
        bestCellFound = False
        # A flag to indicate that a
        #bestCell was found. A cell with at least one segment.
        bestCell = 0   # Cell index with the most active Segment
        bestSegment = 0
        # The segment index for the most active segment
        fewestSegments = 0
        # The cell index of the cell with the
        #least munber of segments
        h = 0           # h is the SegmentIndex of the most
        #active segment for the current cell i
        #print "getBestMatchingCell for x,y = %s,%s"%(c.pos_x,c.pos_y)
        for i in range(self.cellsPerColumn):
            # Find the cell index with the fewest number of segments.
            if len(c.cells[i].segments) < len(c.cells[fewestSegments].segments):
                fewestSegments = i
            h = self.getBestMatchingSegment(c, i, timeStep, True)
            if h >= 0:
                # Need to make sure the best cell actually has a segment.
                if len(c.cells[bestCell].segments) > 0:
                    #print "Best Segment at the moment is segIndex=%s"%bestSegment
                    # Must be larger than or equal to otherwise
                    # cell 0 segment 0 will never be chosen as the best cell
                    if (self.segmentNumSynapsesActive(c.cells[i].segments[h], timeStep, True) >= self.segmentNumSynapsesActive(c.cells[bestCell].segments[bestSegment], timeStep, True)):
                        # Remember the best cell and segment
                        bestCell = i
                        bestSegment = h
                        bestCellFound = True
        if bestCellFound is True:
            #print "returned from GETBESTMATCHINGCELL the cell i=%s with the best segment s=%s"%(bestCell,bestSegment)
            return (bestCell, bestSegment)
        else:
            # Return the first segment from the cell with the fewest segments
            #print "returned from getBestMatchingCell cell i=%s with the fewest number of segments num=%s"%(fewestSegments,len(c.cells[fewestSegments].segments))
            return (fewestSegments, -1)

    def getSegmentActiveSynapses(self, c, i, timeStep, s, newSynapses=False):
        # Returns an segmentUpdate structure. This is used
        #to update the segments and their
        # synapses during learning. It adds the synapses
        #from the segments synapse list
        # that have an active end, to the segmentUpdate
        # structure so these synapses can be updated
        # appropriately (either inc or dec) later during learning.
        # s is the index of the segment in the cells segment list.
        newSegmentUpdate = {'index': s, 'activeSynapses': [],
                            'newSynapses': [], 'sequenceSegment': 0,
                            'createdAtTime': timeStep}
        #print "    getSegmentActiveSynapse called for
        #timeStep = %s x,y,i,s = %s,%s,%s,%s newSyn =
        #%s"%(timeStep,c.pos_x,c.pos_y,i,s,newSynapses)
        # If segment exists then go through an see which synapses are active.
        #Add them to the update structure.
        if s != -1:
            if len(c.cells[i].segments) > 0:
            # Make sure the array isn't empty
                if len(c.cells[i].segments[s].synapses) > 0:
                    for k in range(len(c.cells[i].segments[s].synapses)):
                        end_x = c.cells[i].segments[s].synapses[k].pos_x
                        end_y = c.cells[i].segments[s].synapses[k].pos_y
                        end_cell = c.cells[i].segments[s].synapses[k].cell
                        #print "Synapse ends at (%s,%s,%s)"
                        #%(end_x, end_y, end_cell)
                        # Check to see if the Synapse is
                        #connected to an active cell
                        if self.activeState(self.columns[end_y][end_x], end_cell, timeStep) is True:
                            # If so add it to the updateSegment structure
                            #print "     active synapse starts at
                            #x,y,cell,segIndex = %s,%s,%s,%s"%
                            #(c.pos_x,c.pos_y,i,s)
                            #print "     the synapse ends at x,y,cell
                            #= %s,%s,%s"%(end_x,end_y,end_cell)
                            newSegmentUpdate['activeSynapses'].append(c.cells[i].segments[s].synapses[k])
        if newSynapses is True:
            # Add new synapses that have an active end.
            # We add them  to the segmentUpdate structure. They are added
            # To the actual segment later during learning when the cell is
            # in a learn state.
            newSegmentUpdate['newSynapses'].extend(self.randomActiveSynapses(c, i, s, timeStep))
            #print "     New synapse added to the segmentUpdate"
        # Return the update structure.
        #print "     returned from getSegmentActiveSynapse"
        return newSegmentUpdate

    def adaptSegments(self, c, i, positiveReinforcement):
        # print " adaptSegments x,y,cell = %s,%s,%s positive
        # reinforcement = %r"%(c.pos_x,c.pos_y,i,positiveReinforcement)
        # Adds the new segments to the cell and inc or dec the segments synapses
        # If positive reinforcement is true then segments on the update list
        # get their permanence values increased all others
        # get their permanence decreased.
        # If positive reinforcement is false then decrement
        # the permanence value for the active synapses.
        for j in range(len(c.cells[i].segmentUpdateList)):
            # print "     segUpdateList = %s" % c.cells[i].segmentUpdateList[j]
            segIndex = c.cells[i].segmentUpdateList[j]['index']
            # print "     segIndex = %s"%segIndex
            # If the segment exists
            if segIndex > -1:
                # print "     adapted x,y,cell,segment=%s,%s,%s,%s"%(c.pos_x,c.pos_y,i,c.cells[i].segmentUpdateList[j]['index'])
                for s in c.cells[i].segmentUpdateList[j]['activeSynapses']:
                    # For each synapse in the segments activeSynapse list increment or
                    # decrement their permanence values.
                    # The synapses in the update segment
                    # structure are already in the segment. The
                    # new synapses are not yet however.
                    if positiveReinforcement is True:
                        s.permanence += self.permanenceInc
                        s.permanence = min(1.0, s.permanence)
                    else:
                        s.permanence -= self.permanenceDec
                        s.permanence = max(0.0, s.permanence)
                    # print "     x,y,cell,segment= %s,%s,%s,%s
                    # syn end x,y,cell = %s,%s,%s"%(c.pos_x,c.pos_y,i,
                        # c.cells[i].segmentUpdateList[j]['index'],s.pos_x,
                        # s.pos_y,s.cell)
                    # print "     synapse permanence = %s"%(s.permanence)
                # Decrement the permanence of all synapses in the synapse list
                for s in c.cells[i].segments[segIndex].synapses:
                    s.permanence -= self.permanenceDec
                    s.permanence = max(0.0, s.permanence)
                    # print "     x,y,cell,segment= %s,%s,%s,%s syn end x,
                    # y,cell = %s,%s,%s"%(c.pos_x,c.pos_y,i,j,
                    # s.pos_x,s.pos_y,s.cell)
                    # print "     synapse permanence = %s"%(s.permanence)
                # Add the new Synpases in the structure to the real segment
                # print c.cells[i].segmentUpdateList[j]['newSynapses']
                # print "oldActiveSyn = %s newSyn = %s"
                # %(len(c.cells[i].segments[segIndex].synapses),
                    # len(c.cells[i].segmentUpdateList[j]['newSynapses']))
                c.cells[i].segments[segIndex].synapses.extend(c.cells[i].segmentUpdateList[j]['newSynapses'])
                # Delete synapses that have low permanence values.
                self.deleteWeakSynapses(c, i, segIndex)
            # If the segment is new (the segIndex = -1) add it to the cell
            else:
                newSegment = Segment()
                newSegment.synapses = c.cells[i].segmentUpdateList[j]['newSynapses']
                c.cells[i].segments.append(newSegment)
                #print "     new segment added for x,y,cell,seg =%s,%s,%s,%s"%(c.pos_x,c.pos_y,i,len(c.cells[i].segments)-1)
                #for s in c.cells[i].segments[-1].synapses:
                #    print "Synapse added = %s" % s
                # Used for printing only
                #    print "         synapse ends at x,y=%s,%s" % (s.pos_x, s.pos_y)
        c.cells[i].segmentUpdateList = []
        # Delete the list as the updates have been added.

    def updateActiveState(self, timeStep):
        # TODO
        # Remove this function it goes in a calculator class.
        """
        First function called to update the sequence pooler.
        This function has been modified to the CLA whitepaper but it resembles
        a similar modification made in NUPIC. To turn this feature off just set the
        parameter "minScoreThreshold" in the HTMLayer Class to a large number say 1000000

        It incorporates a scoring system for each cell in an active column.
        Each time a new input pattern activates a column then the cells in that column
        are given a score. The score of a cell is calculated by checking the
        getBestMatchingSegment segments synapses and locating the connected cell with the highest score.
        This score is then incremented and it becomes the current cells score.

        If the score of a cell is larger then minScoreThreshold and no predictive cell was in the
        active column then instead of bursting the column this cell becomes active.
        This active cell means it has been part of an alternative sequence that was also
        being predicted by HTM layer.
        """
        # First reset the active cells calculated from the previous time step.
        #print "       1st SEQUENCE FUNCTION"
        # This is different to CLA paper.
        # First we calculate the score for each cell in the active column
        for c in self.activeColumns:
            #print "\n ACTIVE COLUMN x,y = %s,%s time = %s"%(c.pos_x,c.pos_y,timeStep)
            # Only udate the scores for columns that have changed state from not active to active
            if self.columnActiveState(c, self.timeStep-1) is False:
                highestScore = 0        # Remember the highest score in the column
                c.highestScoredCell = None
                # Remember the index of the cell with
                #the highest score in the column
                for i in range(self.cellsPerColumn):
                    # Check the cell to find a best matching
                    #segment active due to active columns.
                    bestMatchSeg = self.getBestMatchingSegment(c, i, timeStep-1, False)
                    if bestMatchSeg != -1:
                        c.cells[i].score = 1+self.segmentHighestScore(c.cells[i].segments[bestMatchSeg], timeStep-1)
                        #print"Cell x,y,i = %s,%s,%s bestSeg = %s score = %s"%(c.pos_x,c.pos_y,i,
                        #                                                       bestMatchSeg,c.cells[i].score)
                        if c.cells[i].score > highestScore:
                            highestScore = c.cells[i].score
                            c.highestScoredCell = i
                    else:
                        c.cells[i].score = 0

        for c in self.activeColumns:
            # Only update columns that have changed state from not active to active.
            # Any columns that are still active from the last step keep the same
            # state of cells ie. the learning and active cells stay the same.
            if self.columnActiveState(c, self.timeStep-1) is True:
                prevActiveCellIndex = self.findActiveCell(c, self.timeStep-1)
                if len(prevActiveCellIndex) > 0:
                    if len(prevActiveCellIndex) == 1:
                        self.activeStateAdd(c, prevActiveCellIndex, timeStep)
                        self.learnStateAdd(c, prevActiveCellIndex, timeStep)
                        lcChosen = True
                    elif len(prevActiveCellIndex) == self.cellsPerColumn:
                        # The column bursted on the previous timestep.
                        # Leave all cells in the column active.
                        for i in range(self.cellsPerColumn):
                            self.activeStateAdd(c, i, timeStep)
                        # Leave the previous learn cell in the learn state
                        prevLearnCellIndex = self.findLearnCell(c, self.timeStep-1)
                        self.learnStateAdd(c, prevLearnCellIndex, timeStep)
                        lcChosen = True
                    else:
                        print " ERROR findActiveCell returned %s cells active for column x,y = %s,%s" % (len(prevActiveCellIndex),c.pos_x, c.posy)
                else:
                    print " ERROR column x,y = %s,%s was active but no cells are recorded as active" % (c.pos_x, c.posy)
            else:
                # According to the CLA paper
                buPredicted = False
                lcChosen = False
                for i in range(self.cellsPerColumn):
                    # Update the cells according to the CLA paper
                    if self.predictiveState(c, i, timeStep-1) is True:
                        s = self.getActiveSegment(c, i, timeStep-1)
                        # If a segment was found then continue
                        if s != -1:
                            # Since we get the active segments
                            #from 1 time step ago then we need to
                            # find which of these where sequence
                            #segments 1 time step ago. This means they
                            # were predicting that the cell would be active now.
                            if s.sequenceSegment == timeStep-1:
                                buPredicted = True
                                self.activeStateAdd(c, i, timeStep)
                                #learnState = 2
                                #if self.segmentActive(s,timeStep-1,learnState) > 0:
                                lcChosen = True
                                self.learnStateAdd(c, i, timeStep)
                # Different to CLA paper
                # If the column is about to burst because no cell was predicting
                # check the cell with the highest score.
                if c.highestScoredCell is not None:
                    if buPredicted is False and c.cells[c.highestScoredCell].score >= self.minScoreThreshold:
                        #print"best SCORE active x, y, i = %s, %s, %s score = %s"%(c.pos_x, c.pos_y,c.highestScoredCell, c.cells[c.highestScoredCell].score)
                        buPredicted = True
                        self.activeStateAdd(c, c.highestScoredCell, timeStep)
                        lcChosen = True
                        self.learnStateAdd(c, c.highestScoredCell, timeStep)
                        # Add a new Segment
                        sUpdate = self.getSegmentActiveSynapses(c, c.highestScoredCell, timeStep-1, -1, True)
                        sUpdate['sequenceSegment'] = timeStep
                        c.cells[c.highestScoredCell].segmentUpdateList.append(sUpdate)

                # According to the CLA paper
                if buPredicted is False:
                    #print "No cell in this column predicted"
                    # No prediction so the column "bursts".
                    for i in range(self.cellsPerColumn):
                        self.activeStateAdd(c, i, timeStep)
                if lcChosen is False:
                    #print "lcChosen Getting the best matching cell to set as learning cell"
                    # The best matching cell for timeStep-1
                    #is found since we want to find the
                    # cell whose segment was most active one timestep
                    #ago and hence was most predicting.
                    (cell, s) = self.getBestMatchingCell(c, timeStep-1)
                    self.learnStateAdd(c, cell, timeStep)
                    sUpdate = self.getSegmentActiveSynapses(c, cell, timeStep-1, s, True)
                    sUpdate['sequenceSegment'] = timeStep
                    c.cells[cell].segmentUpdateList.append(sUpdate)
    def updatePredictiveState(self, timeStep):
        # The second function call for the sequence pooler.
        # Updates the predictive state of cells.
        #print "\n       2nd SEQUENCE FUNCTION "
        for k in range(len(self.columns)):
            for c in self.columns[k]:
                mostPredCellSynCount = 0
                # This is a count of the largest number
                #of synapses active on any segment on any cell in the column
                mostPredCell = 0
                # This is the cellIndex with the most
                # mostPredCellSynCount. This cell is the
                # highest predictor in the column.
                mostPredSegment = 0
                columnPredicting = False
                for i in range(len(c.cells)):
                    segIndex = 0
                    for s in c.cells[i].segments:
                        # This differs to the CLA.
                        # When all cells are active in a
                        # column this stops them from all causing predictions.
                        # lcchosen will be correctly set when a
                        # cell predicts and is activated by a group of learning cells.
                        #activeState = 1
                        #if self.segmentActive(s,timeStep,activeState) > 0:
                        #learnState = 2
                        # Use active state since a segment sets a cell into the predictive
                        # state when it contains many synapses connected to currently active cells.
                        activeState = 1
                        predictionLevel = self.segmentActive(s, timeStep, activeState)
                        #if predictionLevel > 0:
                        #    print "x,y,cell = %s,%s,%s predLevel =
                        #%s"%(c.pos_x,c.pos_y,i,predictionLevel)
                        # Check that this cell is the highest
                        #predictor so far for the column.
                        if predictionLevel > mostPredCellSynCount:
                            mostPredCellSynCount = predictionLevel
                            mostPredCell = i
                            mostPredSegment = segIndex
                            columnPredicting = True
                        segIndex = segIndex+1
                        # Need this to hand to getSegmentActiveSynapses\
                if columnPredicting is True:
                    # Set the most predicting cell in
                    # the column as the predicting cell.
                    self.predictiveStateAdd(c, mostPredCell, timeStep)
                    # Only create a new update structure if the cell wasn't already predicting
                    if self.predictiveState(c, mostPredCell, timeStep-1) is False:
                        activeUpdate = self.getSegmentActiveSynapses(c, mostPredCell, timeStep, mostPredSegment, False)
                        c.cells[mostPredCell].segmentUpdateList.append(activeUpdate)

    def sequenceLearning(self, timeStep):
        # Third function called for the sequence pooler.
        # The update structures are implemented on the cells
        #print "\n       3rd SEQUENCE FUNCTION "
        for k in range(len(self.columns)):
            for c in self.columns[k]:
                for i in range(len(c.cells)):
                    # print "predictiveStateArray for x,y,i =
                    # %s,%s,%s is latest time = %s"%(c.pos_x,c.pos_y,i,
                        # c.predictiveStateArray[i,0])
                    if ((self.learnState(c, i, timeStep) is True) and
                        (self.learnState(c, i, timeStep-1) is False)):
                        # print "learn state for x,y,cell =
                        # %s,%s,%s"%(c.pos_x,c.pos_y,i)
                        self.adaptSegments(c, i, True)
                    # Trying a different method to the CLA white pages
                    #if self.activeState(c,i,timeStep) ==
                    #False and self.predictiveState(c,i,timeStep-1) is True:
                    if ((self.predictiveState(c, i, timeStep-1) is True and
                        self.predictiveState(c, i, timeStep) is False and
                        self.activeState(c, i, timeStep) is False)):
                        #print "INCORRECT predictive
                        #state for x,y,cell = %s,%s,%s"%(c.pos_x,c.pos_y,i)
                        self.adaptSegments(c, i, False)
                    # After the learning delete segments if they
                    # have to few synapses or too many segments exist.
                    # This must be done after learning since during learning
                    # the index of the segment is used to identify each segment and this
                    # changes when segments are deleted.
                    self.deleteSegments(c, i)
        # Update the output of the layer
        self.updateOutput()

```